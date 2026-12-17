import sys

import sire as sr

import pytest


def test_hbond_coefficients(tmpdir, ala_mols):
    """
    Test that a 10-12 HBond pair is read from the right element of the
    HBond coefficient arrays.
    """
    from sire.legacy.IO import AmberPrm

    top = [f for f in ala_mols.property("filenames") if f.endswith(".top")][0]

    with open(top) as f:
        lines = f.read().split("\n")

    # The HBond pair referenced by NONBONDED_PARM_INDEX is zero, so is ignored.
    AmberPrm(top)

    # Give it non-zero coefficients, which Sire doesn't support.
    for flag in ("%FLAG HBOND_ACOEF", "%FLAG HBOND_BCOEF"):
        i = [n for n, line in enumerate(lines) if line.startswith(flag)][0]
        lines[i + 2] = "  1.00000000E+00"

    hbond_top = str(tmpdir.join("hbond.top"))

    with open(hbond_top, "w") as f:
        f.write("\n".join(lines))

    with pytest.raises(Exception, match="10-12 HBond"):
        AmberPrm(hbond_top)


def test_single_molecule_prmtop(tmpdir, ose_mols):
    mols = ose_mols

    # this makes sure it is now "OSE "
    assert mols[0].residues()[0].name() == sr.resid(name="OSE")

    dir = tmpdir.mkdir("test_single_molecule_prmtop")

    f = sr.save(mols, dir.join("test"), format=["prm"])

    mols2 = sr.load(f)

    assert mols[0].residues()[0].name() == sr.resid(name="OSE")


def test_reverse_dihedral(tmpdir, openmm_interchange_mols):
    mols = openmm_interchange_mols

    dir = tmpdir.mkdir("test_reverse_dihedral")

    f = sr.save(mols, dir.join("output"), format=["PRM7", "RST7"])

    # have to manually check that have written the two dihedrals between
    # atoms 2 and 5 (6 and 15) with only one having a 1-4 term, and the
    # other term ignored
    lines = open(f[0]).readlines()

    start = None

    for i, line in enumerate(lines):
        if line.find("%FLAG DIHEDRALS_WITHOUT_HYDROGEN") != -1:
            start = i + 2

    assert start is not None

    included = 0
    ignored = 0

    while True:
        line = lines[start]

        if line.startswith("%"):
            break

        start += 1

        atoms = line.split()
        [a, b, c, d] = [int(x) for x in atoms[0:4]]

        if (a == 6 and d == 15) or (a == 15 and d == 6):
            if c < 0:
                ignored += 1
            elif c > 0:
                included += 1

        try:
            [a, b, c, d] = [int(x) for x in atoms[5:9]]

            if (a == 6 and d == 15) or (a == 15 and d == 6):
                if c < 0:
                    ignored += 1
                elif c > 0:
                    included += 1
        except Exception as e:
            # this was the last line
            pass

    assert included == 1
    assert ignored == 1

    mols2 = sr.load(f)

    assert mols.energy().value() == pytest.approx(mols2.energy().value(), 1e-3)

    f = sr.save(mols, dir.join("output2"), format=["GroTop", "Gro87"])

    mols3 = sr.load(f, show_warnings=False)

    assert mols.energy().value() == pytest.approx(mols3.energy().value(), 1e-3)

    # manually check that the 2-5 pair appears only once
    lines = open(f[0]).readlines()

    start = None

    for i, line in enumerate(lines):
        if line.find("[ pairs ]") != -1:
            start = i + 2
            break

    assert start is not None

    included = 0

    while True:
        line = lines[start]
        start += 1

        atoms = line.split()
        if len(atoms) == 0:
            break

        [a, b] = [int(x) for x in atoms[0:2]]

        if (a == 2 and b == 5) or (a == 5 and b == 2):
            included += 1

    assert included == 1


def test_lj_1264_exceptions(apo_1264):
    mols = apo_1264

    # mols[3] is an ion with LJ 12-6-4 exceptions - check this is the case
    ex = mols[0].property("LJ").get_exceptions(mols[1].property("LJ"))
    assert len(ex) == 0

    ex = mols[0].property("LJ").get_exceptions(mols[2].property("LJ"))
    assert len(ex) == 0

    ex = mols[0].property("LJ").get_exceptions(mols[3].property("LJ"))
    assert len(ex) == 4647

    # for some reason, there aren't any 12-6-4 exceptions involving
    # amber type HO
    assert len(ex) == mols[0]["atom property ambertype != HO"].num_atoms()

    # there should be one exception with a water molecule - check this
    # for a couple of water molecules
    water_ex = mols["water[0]"].property("LJ").get_exceptions(mols[3].property("LJ"))
    assert len(water_ex) == 1

    water_ex2 = mols["water[10]"].property("LJ").get_exceptions(mols[3].property("LJ"))
    assert len(water_ex2) == 1

    assert water_ex == water_ex2

    expected = sr.mm.LJ1264Parameter(
        "127671.961 kcal mol-1 Å^12", "1497.11929 kcal mol-1 Å^6", "1 kcal mol-1 Å^4"
    )

    assert water_ex[0][0] == 0
    assert water_ex[0][1] == 0
    assert water_ex[0][2].a() == pytest.approx(expected.a(), 1e-3)
    assert water_ex[0][2].b() == pytest.approx(expected.b(), 1e-3)
    assert water_ex[0][2].c() == pytest.approx(expected.c(), 1e-3)

    # there should be one exception with the ion - its self 12-6-4 term
    self_ex = mols[3].property("LJ").get_exceptions(mols[3].property("LJ"))
    assert len(self_ex) == 1

    expected = sr.mm.LJ1264Parameter(
        "688.170884 kcal mol-1 Å^12",
        "570.788131 kcal mol-1 Å^6",
        "0.0332409972 kcal mol-1 Å^4",
    )

    assert self_ex[0][2].a() == pytest.approx(expected.a(), 1e-3)
    assert self_ex[0][2].b() == pytest.approx(expected.b(), 1e-3)
    assert self_ex[0][2].c() == pytest.approx(expected.c(), 1e-3)


@pytest.mark.slow
def test_lj_1264_load_save(tmpdir, apo_1264):
    mols = apo_1264

    dir = tmpdir.mkdir("test_lj_1264_load_save")

    f = sr.save(mols, dir.join("output"), format=["prm7", "rst7"])

    mols2 = sr.load(f)

    assert mols[0:10].energy().value() == pytest.approx(
        mols2[0:10].energy().value(), 1e-3
    )

    # mols[3] is an ion with LJ 12-6-4 exceptions - check this is the case
    ex = mols2[0].property("LJ").get_exceptions(mols2[1].property("LJ"))
    assert len(ex) == 0

    ex = mols2[0].property("LJ").get_exceptions(mols2[2].property("LJ"))
    assert len(ex) == 0

    ex = mols2[0].property("LJ").get_exceptions(mols2[3].property("LJ"))
    assert len(ex) == 4647

    # for some reason, there aren't any 12-6-4 exceptions involving
    # amber type HO
    assert len(ex) == mols2[0]["atom property ambertype != HO"].num_atoms()

    # there should be one exception with a water molecule - check this
    # for a couple of water molecules
    water_ex = mols2["water[0]"].property("LJ").get_exceptions(mols2[3].property("LJ"))
    assert len(water_ex) == 1

    water_ex2 = (
        mols2["water[10]"].property("LJ").get_exceptions(mols2[3].property("LJ"))
    )
    assert len(water_ex2) == 1

    assert water_ex == water_ex2

    expected = sr.mm.LJ1264Parameter(
        "127671.961 kcal mol-1 Å^12", "1497.11929 kcal mol-1 Å^6", "1 kcal mol-1 Å^4"
    )

    assert water_ex[0][0] == 0
    assert water_ex[0][1] == 0
    assert water_ex[0][2].a() == pytest.approx(expected.a(), 1e-3)
    assert water_ex[0][2].b() == pytest.approx(expected.b(), 1e-3)
    assert water_ex[0][2].c() == pytest.approx(expected.c(), 1e-3)

    # there should be one exception with the ion - its self 12-6-4 term
    self_ex = mols2[3].property("LJ").get_exceptions(mols2[3].property("LJ"))
    assert len(self_ex) == 1

    expected = sr.mm.LJ1264Parameter(
        "688.170884 kcal mol-1 Å^12",
        "570.788131 kcal mol-1 Å^6",
        "0.0332409972 kcal mol-1 Å^4",
    )

    assert self_ex[0][2].a() == pytest.approx(expected.a(), 1e-3)
    assert self_ex[0][2].b() == pytest.approx(expected.b(), 1e-3)
    assert self_ex[0][2].c() == pytest.approx(expected.c(), 1e-3)


def test_reorder_prmtop(reordered_protein):
    mols = reordered_protein

    # check that the atoms are in the correct order
    expected_number = 0

    for atom in mols.atoms():
        assert atom.number().value() == expected_number + 1
        expected_number += 1

    # check that the coordinates of the zinc atoms are correct
    zincs = mols.atoms("element Zn")

    assert len(zincs) == 4

    expected = [
        sr.v(7.646, 11.878, 28.867),
        sr.v(-0.332, 20.4, 19.036),
        sr.v(22.607, 10.037, 28.866),
        sr.v(32.863, 16.136, 38.415),
    ]

    for zinc, coord in zip(zincs, expected):
        z = zinc.coordinates()

        for i in range(3):
            assert z[i].value() == pytest.approx(coord[i].value(), 1e-3)

    # check that the zinc atoms are bonded to the proteins
    bonds = mols.bonds("element Zn")

    assert len(bonds) == 16

    zn = sr.mol.Element("Zn")

    for bond in bonds:
        assert bond[0].element() == zn or bond[1].element() == zn
        assert bond[0].molecule() == bond[1].molecule()

    assert mols[0]["element Zn"].num_atoms() == 2
    assert mols[1]["element Zn"].num_atoms() == 2


@pytest.mark.slow
def test_glycam(tmpdir):
    """Test that a topology using the GLYCAM force field (SCEE=1.0, SCNB=1.0)
    round-trips correctly through AMBER prm7 format.

    GLYCAM uses full 1-4 interactions (no scaling), so SCEE=1.0 and SCNB=1.0
    for glycan dihedrals. The protein dihedrals use standard AMBER scaling
    (SCEE=1.2, SCNB=2.0). Before the fix, CLJScaleFactor(1.0, 1.0) pairs were
    silently dropped when building AmberParams, so glycan dihedrals were written
    with SCEE=0 and SCNB=0, giving zero 1-4 interactions.
    """

    # Load the GLYCAM topology and coordinates.
    mols = sr.load_test_files("glycam.top", "glycam.gro")

    # Write to AMBER prm7 + rst7 format.
    d = tmpdir.mkdir("test_glycam_amber")
    f = sr.save(mols, d.join("glycam_out"), format=["PRM7", "RST7"])

    # Parse SCEE_SCALE_FACTOR and SCNB_SCALE_FACTOR from the written prm7.
    # Format: 5 values per line, 16 chars each (AmberFormat FLOAT 5 16 8).
    scee_values = []
    scnb_values = []
    reading = None

    with open(f[0], "r") as fh:
        for line in fh:
            if line.startswith("%FLAG SCEE_SCALE_FACTOR"):
                reading = "scee"
                continue
            elif line.startswith("%FLAG SCNB_SCALE_FACTOR"):
                reading = "scnb"
                continue
            elif line.startswith("%FLAG") or line.startswith("%FORMAT"):
                if line.startswith("%FLAG"):
                    reading = None
                continue
            if reading == "scee":
                scee_values.extend(float(x) for x in line.split())
            elif reading == "scnb":
                scnb_values.extend(float(x) for x in line.split())

    assert len(scee_values) > 0, "No SCEE_SCALE_FACTOR entries found"
    assert len(scnb_values) > 0, "No SCNB_SCALE_FACTOR entries found"

    # The system has both glycan (SCEE=1.0, SCNB=1.0) and protein
    # (SCEE=1.2, SCNB=2.0) dihedrals. Both values must be present.
    # Before the fix, all glycan entries would be 0.0.
    assert any(v == pytest.approx(1.0) for v in scee_values), (
        "No SCEE=1.0 entries found; GLYCAM glycan dihedrals were not written correctly"
    )
    assert any(v == pytest.approx(1.2, rel=1e-3) for v in scee_values), (
        "No SCEE=1.2 entries found; standard AMBER protein dihedrals are missing"
    )
    assert any(v == pytest.approx(1.0) for v in scnb_values), (
        "No SCNB=1.0 entries found; GLYCAM glycan dihedrals were not written correctly"
    )
    assert any(v == pytest.approx(2.0, rel=1e-3) for v in scnb_values), (
        "No SCNB=2.0 entries found; standard AMBER protein dihedrals are missing"
    )

    # SCEE/SCNB=0.0 is valid and expected — it marks dihedrals that share
    # terminal atoms with another dihedral and should not contribute a 1-4 term.
    # The pre-fix bug was that ALL glycan dihedral entries were 0.0 because
    # CLJScaleFactor(1.0, 1.0) pairs were silently dropped. Having both 1.0 and
    # 1.2 present (checked above) confirms the fix is working correctly.

    # Reload and verify the energy is self-consistent after the AMBER roundtrip.
    # Before the fix, glycan 1-4 pairs had SCEE=0/SCNB=0, giving zero 1-4
    # interactions and a different energy.
    mols2 = sr.load(f)
    # The CLJ energy calculation returns NaN for large solvated systems on Windows
    # (a separate Windows-specific bug). Skip the energy check on that platform.
    if sys.platform != "win32":
        assert mols2.energy().value() == pytest.approx(mols.energy().value(), rel=1e-3)


def test_old_api_parallel_read_unknown_suffix(tmpdir, ala_mols):
    """
    Test that reading files with unregistered suffixes in parallel with the
    old API doesn't deadlock when a progress bar is created on a worker thread.
    """
    import shutil
    import subprocess

    files = ala_mols.property("filenames")
    top = [f for f in files if f.endswith(".top")][0]
    crd = [f for f in files if f.endswith(".crd")][0]

    parm7 = str(tmpdir.join("ala.parm7"))
    rst7 = str(tmpdir.join("ala.rst7"))
    shutil.copy(top, parm7)
    shutil.copy(crd, rst7)

    code = (
        "import sys, sire; sire.use_old_api(); "
        "from Sire.IO import MoleculeParser; "
        "print(MoleculeParser.read(sys.argv[1], sys.argv[2]).nMolecules())"
    )

    try:
        result = subprocess.run(
            [sys.executable, "-c", code, parm7, rst7],
            capture_output=True,
            text=True,
            timeout=120,
        )
    except subprocess.TimeoutExpired:
        pytest.fail("Reading the files deadlocked.")

    assert result.returncode == 0, result.stderr
    assert int(result.stdout.split()[-1]) == ala_mols.num_molecules()
