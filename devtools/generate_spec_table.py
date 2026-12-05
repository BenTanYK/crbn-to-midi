"""Generate the frozen CRBN construct table.

Run this offline and commit the output. It is not imported by the package.

The table is derived from two sources:

* the canonical human CRBN sequence, UniProt Q96SW2 (442 residues), and
* the CRBN-midi construct, PDB 8RQA chain A (329 SEQRES residues).

8RQA's author numbering is canonical Q96SW2 numbering, so the 12 stabilising
substitutions are read off by comparing each modelled residue against the
reference at the same position. No mapping constants are needed.

Author numbering cannot see the 23 SEQRES positions that 8RQA does not model,
which include the GSG linker and the stray 'S' cloning artefact. None of the 12
substitutions fall there, and the round-trip test in test_spec.py would fail if
one ever did, since it rebuilds all 329 SEQRES residues from the table.

Usage:
    python devtools/generate_spec_table.py [path/to/8rqa.cif]
"""

import datetime
import pathlib
import sys
import urllib.request

import gemmi

UNIPROT_ACC = "Q96SW2"
UNIPROT_URL = f"https://rest.uniprot.org/uniprotkb/{UNIPROT_ACC}.fasta"
MIDI_PDB_ID = "8RQA"
MIDI_URL = f"https://files.rcsb.org/download/{MIDI_PDB_ID}.cif"

# The DDB1-binding region, removed in its entirety. Flanks E187 and D249 are
# retained and become the cap attachment points.
DELETION = (188, 248)

# Scope of the quality gate. Residues outside it are passed through untouched
# and are never inspected, so a disordered terminus cannot fail a good input.
QC_WINDOW = (47, 436)

# SEQRES positions of 8RQA with no counterpart in CRBN: starting serine residue
# and the GSG linker
MIDI_ORPHANS = {1: "S", 149: "G", 150: "S", 151: "G"}

# Side-chain atoms of each standard residue, in PDB v3 naming, ordered outwards
# from CB. Used to decide which atoms survive a substitution.
SIDE_CHAINS = {
    "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("CB", "CG", "OD1", "ND2"),
    "ASP": ("CB", "CG", "OD1", "OD2"),
    "CYS": ("CB", "SG"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "GLY": (),
    "ILE": ("CB", "CG1", "CG2", "CD1"),
    "LEU": ("CB", "CG", "CD1", "CD2"),
    "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "SER": ("CB", "OG"),
    "THR": ("CB", "OG1", "CG2"),
    "TRP": ("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "VAL": ("CB", "CG1", "CG2"),
}


def three_letter(code: str) -> str:
    """Expand a one-letter residue code, so that ``C`` gives ``CYS``."""
    return gemmi.expand_one_letter(code, gemmi.ResidueKind.AA)


def fetch(url: str, dest: pathlib.Path) -> pathlib.Path:
    """Download ``url`` to ``dest`` unless it is already there."""
    if not dest.exists():
        print(f"fetching {url}")
        with urllib.request.urlopen(url) as response, dest.open("wb") as handle:  # noqa: S310
            handle.write(response.read())
    return dest


def uniprot_sequence(cache: pathlib.Path) -> str:
    text = fetch(UNIPROT_URL, cache).read_text()
    return "".join(
        line.strip() for line in text.splitlines() if not line.startswith(">")
    )


def read_midi(path: pathlib.Path) -> tuple[str, dict[int, str]]:
    """Return 8RQA's SEQRES, and its modelled residues keyed by author number.

    SEQRES is the construct as designed, including residues that were never
    modelled; the second value is only what the crystal actually shows, as
    ``{author residue number: one-letter code}``. Since 8RQA's author numbering
    is canonical Q96SW2 numbering, those keys are canonical positions.
    """
    structure = gemmi.read_structure(str(path))
    structure.setup_entities()

    # One polymer chain is expected. Guarding here rules out being handed the
    # wrong structure, and rules out silently merging the chains of a multimer.
    chains = [chain for chain in structure[0] if len(chain.get_polymer())]
    if len(chains) != 1:
        raise SystemExit(f"expected one polymer chain in {path}, found {len(chains)}")

    # get_polymer() asks whether a residue belongs to the protein chain, which
    # is the question we want. Filtering on residue type instead would also
    # admit a free amino acid bound as a ligand.
    polymer = chains[0].get_polymer()
    seqres = gemmi.one_letter_code(structure.get_entity_of(polymer).full_sequence)

    modelled_by_position: dict[int, str] = {}
    for residue in polymer:
        number = residue.seqid.num
        if number is None:  # a polymer residue always carries one
            raise SystemExit(f"unnumbered residue {residue.name} in {path}")
        code = gemmi.find_tabulated_residue(residue.name).one_letter_code
        modelled_by_position[number] = code.upper()

    return seqres.upper(), modelled_by_position


def find_substitutions(
    reference: str, modelled_by_position: dict[int, str]
) -> dict[int, str]:
    """Return {canonical position: residue 8RQA has there instead}.

    8RQA is numbered canonically, so this is a direct comparison against the
    reference at the same position. A wrongly numbered input would show up
    immediately as hundreds of differences rather than twelve.
    """
    return {
        position: modelled
        for position, modelled in sorted(modelled_by_position.items())
        if reference[position - 1] != modelled
    }


def atoms_to_delete(wild: str, mutant: str) -> tuple[str, ...]:
    """Side-chain atoms of the wild-type residue that the mutant cannot keep.

    ``wild`` is the canonical CRBN residue and ``mutant`` the residue 8RQA has
    in its place, both as three-letter PDB names keying ``SIDE_CHAINS``, so
    Q134E is called as ``atoms_to_delete("GLN", "GLU")`` and returns
    ``("NE2",)``.

    A substitution renames the residue and removes these atoms; tleap rebuilds
    the rest. PDB atom names are positional, so where the mutant uses the same
    name the wild-type atom is already in the right place and its torsion is
    preserved for free. Q134E keeps the most on that basis: GLN and GLU share
    CB, CG, CD and OE1, so only NE2 goes.

    Atoms are listed outwards from CB and the walk stops at the first name the
    mutant does not use, rather than keeping every shared name. That is what
    stops an atom being kept once its parent has gone: LEU and ILE both have a
    CD1, but LEU's hangs off CG and ILE's off CG1, so keeping LEU's CD1 while
    deleting CG would leave it bonded to nothing.

    The walk is a linear-chain approximation of connectivity, exact for
    unbranched side chains. Where a residue branches at CB the listed order of
    the two substituents decides the answer, so T359I depends on THR being
    written CB, OG1, CG2: that drops both and lets tleap rebuild the whole side
    chain, which cannot produce allo-isoleucine. The expected atom sets for all
    twelve substitutions are pinned in the tests.
    """
    source = SIDE_CHAINS[wild]
    allowed = SIDE_CHAINS[mutant]

    keep = []
    for atom in source:
        if atom not in allowed:
            break
        keep.append(atom)

    return tuple(atom for atom in source if atom not in keep)


def main() -> None:
    root = pathlib.Path(__file__).resolve().parent.parent
    cache = pathlib.Path(__file__).parent / ".cache"
    cache.mkdir(exist_ok=True)

    # CRBN canonical sequence - single letter codes
    reference = uniprot_sequence(cache / f"{UNIPROT_ACC}.fasta")
    if len(reference) != 442:
        raise SystemExit(
            f"expected 442 residues in {UNIPROT_ACC}, got {len(reference)}"
        )

    midi_path = (
        pathlib.Path(sys.argv[1])
        if len(sys.argv) > 1
        else fetch(MIDI_URL, cache / f"{MIDI_PDB_ID}.cif")
    )
    midi, modelled_by_position = read_midi(midi_path)  # MIDI sequence and numbering
    if len(midi) != 329:
        raise SystemExit(f"expected 329 residues in {MIDI_PDB_ID}, got {len(midi)}")

    for position, residue in MIDI_ORPHANS.items():
        if midi[position - 1] != residue:
            raise SystemExit(f"{MIDI_PDB_ID} SEQRES {position} is not {residue}")

    substitutions = find_substitutions(reference, modelled_by_position)
    if len(substitutions) != 12:
        raise SystemExit(f"expected 12 substitutions, found {len(substitutions)}")

    unchecked = sorted(
        set(range(QC_WINDOW[0], QC_WINDOW[1] + 1))
        - set(modelled_by_position)
        - set(range(DELETION[0], DELETION[1] + 1))
    )

    rows = []
    for crbn_pos, crbn_aa in enumerate(reference, start=1):
        in_window = QC_WINDOW[0] <= crbn_pos <= QC_WINDOW[1]
        zone = "active" if in_window else "pass_through"

        if DELETION[0] <= crbn_pos <= DELETION[1]:
            action, mutant_aa, delete_atoms = "delete", "-", "-"
        elif crbn_pos in substitutions:
            mutant_aa = substitutions[crbn_pos]
            dropped = atoms_to_delete(three_letter(crbn_aa), three_letter(mutant_aa))
            action = "mutate"
            delete_atoms = ",".join(dropped) if dropped else "-"
        else:
            action, mutant_aa, delete_atoms = "unchanged", "-", "-"

        rows.append((crbn_pos, crbn_aa, zone, action, mutant_aa, delete_atoms))

    out = root / "crbn_to_midi" / "data" / "crbn_spec.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as handle:
        handle.write(f"# CRBN construct table, generated {datetime.date.today()}\n")
        handle.write(
            f"# reference: UniProt {UNIPROT_ACC} ({len(reference)} residues)\n"
        )
        handle.write(f"# construct: PDB {MIDI_PDB_ID} ({len(midi)} SEQRES residues)\n")
        handle.write(
            f"# deletion: {DELETION[0]}-{DELETION[1]}   "
            f"qc window: {QC_WINDOW[0]}-{QC_WINDOW[1]}\n"
        )
        handle.write("# generated by devtools/generate_spec_table.py\n")
        handle.write("crbn_pos\tcrbn_aa\tzone\taction\tmutant_aa\tdelete_atoms\n")
        for row in rows:
            handle.write("\t".join(str(field) for field in row) + "\n")

    fixture = (
        root / "crbn_to_midi" / "tests" / "data" / f"{MIDI_PDB_ID.lower()}_seqres.txt"
    )
    fixture.write_text(midi + "\n")

    print(f"wrote {out} ({len(rows)} rows)")
    print(f"wrote {fixture} ({len(midi)} residues)")
    print(
        f"compared {len(modelled_by_position)} modelled residues; "
        f"{len(unchecked)} unmodelled in the window: {unchecked}"
    )
    print(
        "substitutions: "
        + "  ".join(
            f"{reference[p - 1]}{p}{t}" for p, t in sorted(substitutions.items())
        )
    )


if __name__ == "__main__":
    main()
