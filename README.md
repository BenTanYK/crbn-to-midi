<h1 align="center">crbn-to-midi</h1>

<p align="center">A minimal structural editor for converting a CRBN input PDB file to a construct stable in isolation</p>

<p align="center">
  <a href="https://github.com/BenTanYK/crbn-to-midi/actions?query=workflow%3Aci">
    <img alt="ci" src="https://github.com/BenTanYK/crbn-to-midi/actions/workflows/ci.yaml/badge.svg" />
  </a>
  <a href="https://codecov.io/gh/BenTanYK/crbn-to-midi/branch/main">
    <img alt="coverage" src="https://codecov.io/gh/BenTanYK/crbn-to-midi/branch/main/graph/badge.svg" />
  </a>
  <a href="https://opensource.org/licenses/MIT">
    <img alt="license" src="https://img.shields.io/badge/License-MIT-yellow.svg" />
  </a>
</p>

---

Full-length cereblon (CRBN) is not stable in molecular dynamics without its DDB1
scaffold. `crbn-to-midi` prepares a CRBN structure for simulation on its own, by
truncating the DDB1-binding region and optionally applying the 12 stabilising
substitutions of the published CRBN-midi construct ([Kroupova et al., *Nat Commun* **15**:8885 (2024)](https://doi.org/10.1038/s41467-024-52871-9)).

Given a PDB or mmCIF file it will:

1. Identify the CRBN chains by alignment against canonical UniProt Q96SW2
2. Delete the DDB1-binding region (residues **188-248**) and cap the break with
   ACE/NME groups built from the discarded atoms
3. Rename the 12 substituted residues and strip the side-chain atoms the new
   residue does not have
4. Write the product alongside a JSON record of everything it changed

Note that this tool does **not** rebuild side chains, model missing
loops, minimise, protonate, or clean up your input in any other way.In particular the `GSG` linker replacing the DDB1-binding region in the original CRBN-midi complex is not added.
Side chains at the
mutated positions are left incomplete for `tleap` or `pdb4amber` to rebuild, and the
input is expected to be complete over the region being kept. Bad input is reported, not
repaired.

## Installation

```shell
uv tool install crbn-to-midi     # the CLI, isolated and on your PATH
uvx crbn-to-midi --help          # or run it without installing
pip install crbn-to-midi         # or install it into an environment
```

The only dependencies are [gemmi](https://gemmi.readthedocs.io/) and
[click](https://click.palletsprojects.com/), both of which ship wheels for every
common platform.


## Getting Started

To get started, see the [documentation](https://BenTanYK.github.io/crbn-to-midi/latest/).
