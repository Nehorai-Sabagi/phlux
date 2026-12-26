"""Unit tests for PDB parsing, charge centroids, and biochemical masking."""

from pathlib import Path

import numpy as np
import pytest

from backend.core.parser import (
    MaskReason,
    parse_pdb_file,
    parse_pdb_text,
)


def _pdb_line(
    record: str,
    serial: int,
    atom_name: str,
    res_name: str,
    chain_id: str,
    res_seq: int,
    x: float,
    y: float,
    z: float,
    *,
    alt_loc: str = " ",
    i_code: str = " ",
    occupancy: float = 1.0,
    bfactor: float = 95.0,
    element: str = "",
) -> str:
    """Format a strict wwPDB v3.30 78-character ATOM/HETATM line."""
    atom_field = (
        f"{atom_name:<4s}" if len(atom_name) == 4 else f" {atom_name:<3s}"
    )
    return (
        f"{record:<6s}{serial:5d} {atom_field}{alt_loc:1s}"
        f"{res_name:>3s} {chain_id:1s}{res_seq:4d}{i_code:1s}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{bfactor:6.2f}"
        f"          {element:>2s}"
    )


def test_parse_centroids_termini_plddt_and_readonly_arrays() -> None:
    """Verify resonance centroid averaging, termini inclusion, and array immutability."""
    pdb = "\n".join(
        [
            _pdb_line("ATOM", 1, "N", "ASP", "A", 1, 0.0, 0.0, 0.0, bfactor=92.0, element="N"),
            _pdb_line("ATOM", 2, "OD1", "ASP", "A", 1, 2.0, 0.0, 0.0, bfactor=90.0, element="O"),
            _pdb_line("ATOM", 3, "OD2", "ASP", "A", 1, 4.0, 0.0, 0.0, bfactor=80.0, element="O"),
            _pdb_line("ATOM", 4, "ND1", "HIS", "A", 2, 10.0, 2.0, 0.0, bfactor=88.0, element="N"),
            _pdb_line("ATOM", 5, "NE2", "HIS", "A", 2, 10.0, 4.0, 0.0, bfactor=88.0, element="N"),
            _pdb_line("ATOM", 6, "O", "HIS", "A", 2, 12.0, 0.0, 0.0, bfactor=70.0, element="O"),
            _pdb_line("ATOM", 7, "OXT", "HIS", "A", 2, 14.0, 0.0, 0.0, bfactor=70.0, element="O"),
        ]
    )

    structure = parse_pdb_text(pdb)
    ids = [r.residue_id for r in structure.residues]
    assert ids == ["A:1:NTER", "A:1:ASP", "A:2:HIS", "A:2:CTER"]

    # ASP OD1/OD2 midpoint = (3, 0, 0), pLDDT average = 85.0
    assert np.allclose(structure.coords[1], [3.0, 0.0, 0.0])
    assert structure.plddt[1] == pytest.approx(85.0)
    # HIS ND1/NE2 midpoint = (10, 3, 0)
    assert np.allclose(structure.coords[2], [10.0, 3.0, 0.0])
    # CTER O/OXT midpoint = (13, 0, 0)
    assert np.allclose(structure.coords[3], [13.0, 0.0, 0.0])
    assert np.all(structure.is_titratable)
    assert structure.warnings == ()

    # Vectorized arrays must be read-only
    with pytest.raises(ValueError, match="read-only"):
        structure.coords[0, 0] = 999.0


def test_disulfide_masking_uses_geometric_sg_distance() -> None:
    """CYS pairs within 2.2 A are masked as DISULFIDE; distant CYS remains active."""
    pdb = "\n".join(
        [
            _pdb_line("ATOM", 1, "SG", "CYS", "A", 10, 0.0, 0.0, 0.0, element="S"),
            _pdb_line("ATOM", 2, "SG", "CYS", "A", 25, 2.03, 0.0, 0.0, element="S"),
            _pdb_line("ATOM", 3, "SG", "CYS", "A", 40, 15.0, 0.0, 0.0, element="S"),
        ]
    )

    structure = parse_pdb_text(pdb, include_termini=False)
    assert [r.mask_reason for r in structure.residues] == [
        MaskReason.DISULFIDE,
        MaskReason.DISULFIDE,
        MaskReason.NONE,
    ]
    assert structure.is_titratable.tolist() == [False, False, True]


def test_metal_coordination_masking_and_fixed_charge_retention() -> None:
    """Zinc-coordinating residues are masked while ZN(+2) is retained as a fixed ion."""
    pdb = "\n".join(
        [
            _pdb_line("ATOM", 1, "SG", "CYS", "A", 5, 2.3, 0.0, 0.0, element="S"),
            _pdb_line("ATOM", 2, "ND1", "HIS", "A", 12, 0.0, 4.0, 0.0, element="N"),
            _pdb_line("ATOM", 3, "NE2", "HIS", "A", 12, 0.0, 2.1, 0.0, element="N"),
            _pdb_line("ATOM", 4, "OE1", "GLU", "A", 20, 10.0, 0.0, 0.0, element="O"),
            _pdb_line("ATOM", 5, "OE2", "GLU", "A", 20, 12.0, 0.0, 0.0, element="O"),
            _pdb_line("HETATM", 6, "ZN", "ZN", "A", 101, 0.0, 0.0, 0.0, element="ZN"),
            _pdb_line("HETATM", 7, "O", "HOH", "A", 201, 1.5, 0.0, 0.0, element="O"),
        ]
    )

    structure = parse_pdb_text(pdb, include_termini=False)
    # Note: HIS centroid is at (0, 3.05, 0) > 2.8 A, yet NE2 is at 2.1 A -> must be masked!
    assert [r.mask_reason for r in structure.residues] == [
        MaskReason.METAL_COORDINATED,
        MaskReason.METAL_COORDINATED,
        MaskReason.NONE,
    ]
    assert structure.is_titratable.tolist() == [False, False, True]
    assert len(structure.metals) == 1
    assert structure.metals[0].element == "ZN"
    assert structure.metal_charges.tolist() == [2.0]
    assert np.allclose(structure.metal_coords, [[0.0, 0.0, 0.0]])


def test_altloc_deterministic_occupancy_and_tie_break() -> None:
    """Higher occupancy wins; exact ties break lexicographically ('A' before 'B')."""
    pdb = "\n".join(
        [
            # LYS 1: altLoc B has higher occupancy (0.7 vs 0.3) -> B must win
            _pdb_line("ATOM", 1, "NZ", "LYS", "A", 1, 1.0, 0.0, 0.0, alt_loc="A", occupancy=0.30, element="N"),
            _pdb_line("ATOM", 2, "NZ", "LYS", "A", 1, 9.0, 0.0, 0.0, alt_loc="B", occupancy=0.70, element="N"),
            # LYS 2: exact 0.5/0.5 tie, listed B before A -> A must still win
            _pdb_line("ATOM", 3, "NZ", "LYS", "A", 2, 20.0, 0.0, 0.0, alt_loc="B", occupancy=0.50, element="N"),
            _pdb_line("ATOM", 4, "NZ", "LYS", "A", 2, 15.0, 0.0, 0.0, alt_loc="A", occupancy=0.50, element="N"),
        ]
    )

    structure = parse_pdb_text(pdb, include_termini=False)
    assert len(structure.residues) == 2
    assert np.allclose(structure.coords[0], [9.0, 0.0, 0.0])
    assert np.allclose(structure.coords[1], [15.0, 0.0, 0.0])


def test_multi_model_nmr_parses_only_first_model() -> None:
    """Multi-model ensembles keep Model 1 coordinates and record a warning."""
    pdb = "\n".join(
        [
            "MODEL        1",
            _pdb_line("ATOM", 1, "NZ", "LYS", "A", 1, 1.0, 2.0, 3.0, element="N"),
            "ENDMDL",
            "MODEL        2",
            _pdb_line("ATOM", 2, "NZ", "LYS", "A", 1, 99.0, 99.0, 99.0, element="N"),
            "ENDMDL",
        ]
    )

    structure = parse_pdb_text(pdb, include_termini=False)
    assert len(structure.residues) == 1
    assert np.allclose(structure.coords[0], [1.0, 2.0, 3.0])
    assert any("Model 1" in w for w in structure.warnings)


def test_truncated_cterm_oxt_fallback_and_missing_sidechain_atoms() -> None:
    """Missing OXT skips CTER gracefully; partial/missing sidechains warn cleanly."""
    pdb = "\n".join(
        [
            # ASP 1 has OD1 only (missing OD2) -> graceful fallback to OD1
            _pdb_line("ATOM", 1, "N", "ASP", "A", 1, 0.0, 0.0, 0.0, element="N"),
            _pdb_line("ATOM", 2, "OD1", "ASP", "A", 1, 5.0, 0.0, 0.0, element="O"),
            # LYS 2 missing NZ completely -> skipped with warning; also lacks OXT -> CTER skipped
            _pdb_line("ATOM", 3, "CA", "LYS", "A", 2, 8.0, 0.0, 0.0, element="C"),
            _pdb_line("ATOM", 4, "O", "LYS", "A", 2, 9.0, 0.0, 0.0, element="O"),
        ]
    )

    structure = parse_pdb_text(pdb, include_termini=True)
    assert [r.residue_id for r in structure.residues] == ["A:1:NTER", "A:1:ASP"]
    assert np.allclose(structure.coords[1], [5.0, 0.0, 0.0])
    assert any("OD2" in w for w in structure.warnings)
    assert any("LYS" in w and "skipped" in w for w in structure.warnings)
    assert any("OXT" in w for w in structure.warnings)


def test_empty_input_raises_and_non_titratable_chain_returns_empty_arrays() -> None:
    """Corrupt/empty PDB raises ValueError; poly-ALA without termini returns empty arrays."""
    with pytest.raises(ValueError, match="No valid ATOM"):
        parse_pdb_text("REMARK empty file\n")

    poly_ala = _pdb_line("ATOM", 1, "CA", "ALA", "A", 1, 1.0, 2.0, 3.0, element="C")
    structure = parse_pdb_text(poly_ala, include_termini=False)
    assert structure.residues == ()
    assert structure.coords.shape == (0, 3)
    assert structure.metal_coords.shape == (0, 3)


def test_parse_pdb_file_reads_from_disk(tmp_path: Path) -> None:
    """Verify file-based helper delegates cleanly to parse_pdb_text."""
    pdb_file = tmp_path / "mini.pdb"
    pdb_file.write_text(
        _pdb_line("ATOM", 1, "OH", "TYR", "A", 7, 3.0, 4.0, 5.0, element="O") + "\n",
        encoding="utf-8",
    )

    structure = parse_pdb_file(pdb_file, include_termini=False)
    assert len(structure.residues) == 1
    assert structure.residues[0].residue_id == "A:7:TYR"
    assert np.allclose(structure.coords[0], [3.0, 4.0, 5.0])
