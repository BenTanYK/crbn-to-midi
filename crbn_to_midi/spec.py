"""The frozen CRBN-midi construct definition.

Everything the package knows about the construct lives in one table,
``data/crbn_spec.tsv``, which holds one row per canonical CRBN position and
says what happens to it: nothing, deletion, or substitution. This module reads
that table and nothing else. It never touches a structure file.

The table is generated offline by ``devtools/generate_spec_table.py`` from
UniProt Q96SW2 and PDB 8RQA, and committed. Boundaries are read from the table
rather than written here a second time, so there is a single source of truth
and no pair of constants that can drift apart.

Positions are canonical Q96SW2 numbering throughout, counting from 1. An input
structure's own numbering is aligned to this reference elsewhere; by the time a
position reaches this module it is canonical.
"""

import importlib.resources
from collections.abc import Callable
from dataclasses import dataclass
from enum import StrEnum

DATA_FILE = "crbn_spec.tsv"

#: Column order the table must have, checked on load.
COLUMNS = ("crbn_pos", "crbn_aa", "zone", "action", "mutant_aa", "delete_atoms")

#: The table writes this where a field does not apply.
BLANK = "-"


class Zone(StrEnum):
    """Whether a position is in scope for editing and quality control."""

    ACTIVE = "active"
    PASS_THROUGH = "pass_through"


class Action(StrEnum):
    """What the conversion does to a position."""

    UNCHANGED = "unchanged"
    DELETE = "delete"
    MUTATE = "mutate"


@dataclass(frozen=True, slots=True)
class SpecRow:
    """What the construct does to one canonical CRBN position.

    ``mutant_aa`` is set only when ``action`` is ``MUTATE``, and ``delete_atoms``
    only then as well, though it is empty for G302D, which adds atoms without
    removing any. Both residue fields are single letter codes, as the table
    stores them.

    ``delete_atoms`` names the wild-type side-chain atoms that the substitution
    cannot keep, in PDB v3 naming. The remaining atoms are already in the right
    place, since PDB atom names are positional, so renaming the residue and
    removing these atoms leaves a partial side chain for tleap to complete.
    """

    crbn_pos: int
    crbn_aa: str
    zone: Zone
    action: Action
    mutant_aa: str | None
    delete_atoms: tuple[str, ...]


def _parse(text: str) -> tuple[SpecRow, ...]:
    """Read the table, skipping the ``#`` provenance header."""
    lines = [line for line in text.splitlines() if line and not line.startswith("#")]
    if not lines:
        raise ValueError(f"{DATA_FILE} is empty")

    header = tuple(lines[0].split("\t"))
    if header != COLUMNS:
        raise ValueError(f"{DATA_FILE} has columns {header}, expected {COLUMNS}")

    rows = []
    for line in lines[1:]:
        fields = line.split("\t")
        if len(fields) != len(COLUMNS):
            raise ValueError(f"{DATA_FILE}: expected {len(COLUMNS)} fields in {line!r}")
        position, residue, zone, action, mutant, delete = fields

        rows.append(
            SpecRow(
                crbn_pos=int(position),
                crbn_aa=residue,
                zone=Zone(zone),
                action=Action(action),
                mutant_aa=None if mutant == BLANK else mutant,
                delete_atoms=() if delete == BLANK else tuple(delete.split(",")),
            )
        )

    return tuple(rows)


def _span(
    rows: tuple[SpecRow, ...], selects: Callable[[SpecRow], bool], what: str
) -> tuple[int, int]:
    """First and last position matching ``selects``, which must be one block.

    The package treats both the deletion and the active window as ranges, so a
    table describing either as scattered positions would be silently truncated
    to its bounds. Checking here is what makes reading them off the table safe.
    """
    positions = [row.crbn_pos for row in rows if selects(row)]
    if not positions:
        raise ValueError(f"{DATA_FILE} has no {what} rows")
    if positions != list(range(positions[0], positions[-1] + 1)):
        raise ValueError(f"{DATA_FILE}: {what} rows are not contiguous")
    return positions[0], positions[-1]


def _validate(rows: tuple[SpecRow, ...]) -> None:
    """Check the invariants the rest of the package relies on.

    These guard against a corrupted or hand-edited table, not against a bug in
    the generator. Counts that are biological facts rather than structural ones,
    such as the twelve substitutions, are pinned in the tests instead.
    """
    expected = list(range(1, len(rows) + 1))
    if [row.crbn_pos for row in rows] != expected:
        raise ValueError(f"{DATA_FILE}: positions are not 1..{len(rows)} in order")

    for row in rows:
        if len(row.crbn_aa) != 1 or not row.crbn_aa.isupper():
            raise ValueError(f"{DATA_FILE}: {row.crbn_pos} has residue {row.crbn_aa!r}")

        if row.action is Action.MUTATE:
            if row.mutant_aa is None:
                raise ValueError(f"{DATA_FILE}: {row.crbn_pos} mutates to nothing")
            if row.mutant_aa == row.crbn_aa:
                raise ValueError(f"{DATA_FILE}: {row.crbn_pos} mutates to itself")
        elif row.mutant_aa is not None or row.delete_atoms:
            raise ValueError(
                f"{DATA_FILE}: {row.crbn_pos} is {row.action} but names residues"
            )

        if row.action is Action.DELETE and row.zone is not Zone.ACTIVE:
            raise ValueError(
                f"{DATA_FILE}: {row.crbn_pos} is deleted outside the window"
            )


def _load() -> tuple[SpecRow, ...]:
    # Named rather than taken from __package__, which is typed as optional and
    # is None for a module run as a script.
    table = importlib.resources.files("crbn_to_midi") / "data" / DATA_FILE
    rows = _parse(table.read_text(encoding="utf-8"))
    _validate(rows)
    return rows


#: Every canonical position, in order, one row each.
SPEC: tuple[SpecRow, ...] = _load()

#: The same rows, keyed by canonical position.
BY_POSITION: dict[int, SpecRow] = {row.crbn_pos: row for row in SPEC}

#: Canonical human CRBN, UniProt Q96SW2, as a single letter sequence.
REFERENCE: str = "".join(row.crbn_aa for row in SPEC)

#: The stabilising substitutions, in position order.
MUTATIONS: tuple[SpecRow, ...] = tuple(
    row for row in SPEC if row.action is Action.MUTATE
)

#: Inclusive bounds of the DDB1-binding region, removed in its entirety. The
#: residues either side are retained and become the cap attachment points.
DELETION: tuple[int, int] = _span(
    SPEC, lambda row: row.action is Action.DELETE, "delete"
)

#: Inclusive bounds of the region that is edited and quality controlled.
#: Residues outside it are passed through untouched and never inspected, so a
#: disordered terminus cannot fail an otherwise good input.
ACTIVE_WINDOW: tuple[int, int] = _span(
    SPEC, lambda row: row.zone is Zone.ACTIVE, "active"
)

__all__ = [
    "ACTIVE_WINDOW",
    "BY_POSITION",
    "DELETION",
    "MUTATIONS",
    "REFERENCE",
    "SPEC",
    "Action",
    "SpecRow",
    "Zone",
]
