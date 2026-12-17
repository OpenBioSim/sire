import pytest
import sire as sr


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
@pytest.mark.parametrize(
    "smiles",
    [
        "C1CCCCC1",
        "C",
        "OC[C@H](O)[C@H](O)[C@@H](O)[C@@H](O)CO",
        "C[C@H](N)C(=O)O",  # L-alanine
        "C[C@@H](N)C(=O)O",  # D-alanine
    ],
)
def test_rdkit(smiles):
    mol = sr.smiles(smiles)
    assert mol.smiles() == smiles


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_chirality():
    l_ala = sr.smiles("C[C@H](N)C(=O)O")
    d_ala = sr.smiles("C[C@@H](N)C(=O)O")

    assert d_ala["C2"].property("chirality").is_clockwise()
    assert l_ala["C2"].property("chirality").is_counter_clockwise()


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_hybridization():
    l_ala = sr.smiles("C[C@H](N)C(=O)O")

    for c in l_ala["element carbon"]:
        bonds = c["bonds to *"]

        if len(bonds) == 3:
            assert c.property("hybridization").is_sp2()
        elif len(bonds) == 4:
            assert c.property("hybridization").is_sp3()
        else:
            print("WEIRD BONDS", c, bonds)
            assert False

    for n in l_ala["element nitrogen"]:
        bonds = n["bonds to *"]

        if len(bonds) == 2:
            assert n.property("hybridization").is_sp2()
        elif len(bonds) == 3:
            assert n.property("hybridization").is_sp3()
        else:
            print("WEIRD BONDS", n, bonds)
            assert False


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_hybridization2():
    mol = sr.smiles("CN1C=NC2=C1C(=O)N(C(=O)N2C)C")

    expected = [
        "SP3",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP2",
        "SP3",
        "SP3",
    ]

    for atom, e in zip(mol.atoms(), expected):
        assert atom.property("hybridization").to_rdkit() == e


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_returns_null():
    # This molecule should construct if sanitization is turned off
    mol = sr.smiles("c3cc[c+]2cc(C1CCCC1)[nH]c2c3", must_sanitize=False)

    assert mol.num_atoms() == 36

    # coordinates should be possible, albeit likely wrong!
    assert mol.has_property("coordinates")

    # We should raise an exception if sanitization fails
    # and `must_sanitize` is True
    with pytest.raises(ValueError):
        mol = sr.smiles("c3cc[c+]2cc(C1CCCC1)[nH]c2c3", must_sanitize=True)

    # this should be the default
    with pytest.raises(ValueError):
        mol = sr.smiles("c3cc[c+]2cc(C1CCCC1)[nH]c2c3")


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_infer_bonds(ejm55_sdf, ejm55_gro):
    sdf = ejm55_sdf[0].molecule()
    gro = ejm55_gro["not (protein or water)"].molecule()

    assert sdf.smiles() == gro.smiles()

    match_sdf = sdf["smarts [NX3][CX3](=[OX1])[#6]"]
    match_gro = gro["smarts [NX3][CX3](=[OX1])[#6]"]

    assert len(match_sdf) == 1
    assert len(match_gro) == 1

    for s, g in zip(match_sdf, match_gro):
        assert s.number() == g.number()


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_preserve_info(ala_mols, ejm55_gro):
    mol0 = ala_mols[0]
    mol1 = ejm55_gro["not (protein or water)"].molecule()

    r0 = sr.convert.to(mol0, "rdkit")
    r1 = sr.convert.to(mol1, "rdkit")

    m0 = sr.convert.to(r0, "sire")
    m1 = sr.convert.to(r1, "sire")

    for mol, m in [(mol0, m0), (mol1, m1)]:
        for res0, res1 in zip(mol.residues(), m.residues()):
            assert res0.name() == res1.name()
            assert res0.number() == res1.number()

        for atom0, atom1 in zip(mol.atoms(), m.atoms()):
            assert atom0.name() == atom1.name()
            assert atom0.number() == atom1.number()

            res0 = atom0.residue()
            res1 = atom1.residue()

            assert res0.name() == res1.name()
            assert res0.number() == res1.number()


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_force_infer():
    mol = sr.load_test_files("missing_cyanide_bond.sdf")[0]

    rdmol = sr.convert.to(mol, "rdkit", map={"force_stereo_inference": False})
    rdmol_infer = sr.convert.to(mol, "rdkit", map={"force_stereo_inference": True})

    bond = rdmol.GetBonds()[0].GetBondType().name
    bond_infer = rdmol_infer.GetBonds()[0].GetBondType().name

    assert bond == "SINGLE"
    assert bond_infer == "TRIPLE"


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_bond_order_inference():
    """
    Formal charges inferred from AMBER topology (no bond orders) should
    match those obtained from an SDF file (explicit bond orders).
    """

    mol_prm = sr.load_test_files("bond_order_issue.prm7", "bond_order_issue.rst7")[0]
    mol_sdf = sr.load_test_files("bond_order_issue.sdf")[0]

    rdmol_prm = sr.convert.to_rdkit(mol_prm)
    rdmol_sdf = sr.convert.to_rdkit(mol_sdf)

    charges_prm = [atom.GetFormalCharge() for atom in rdmol_prm.GetAtoms()]
    charges_sdf = [atom.GetFormalCharge() for atom in rdmol_sdf.GetAtoms()]

    assert charges_prm == charges_sdf

    # SMILES should also agree between the two loading paths
    assert mol_prm.smiles() == mol_sdf.smiles()


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_mdanalysis_fallback(ejm55_sdf, ejm55_gro):
    """
    With determine_bond_orders=False, bond orders are inferred via the
    MDAnalysis callback. If no callback is registered this must raise
    rather than silently leaving all bonds single.
    """
    import importlib.util
    from sire.legacy.Convert import _set_bond_order_inference_callback

    sdf = ejm55_sdf[0].molecule()
    gro = ejm55_gro["not (protein or water)"].molecule()

    has_mdanalysis = importlib.util.find_spec("MDAnalysis") is not None

    try:
        _set_bond_order_inference_callback(None)

        with pytest.raises(RuntimeError, match="MDAnalysis is not installed"):
            sr.convert.to_rdkit(gro, determine_bond_orders=False)
    finally:
        if has_mdanalysis:
            from sire.legacy.Convert import _infer_bond_info_via_mdanalysis

            _set_bond_order_inference_callback(_infer_bond_info_via_mdanalysis)

    if has_mdanalysis:
        from rdkit import Chem

        rdmol_gro = sr.convert.to_rdkit(gro, determine_bond_orders=False)
        rdmol_sdf = sr.convert.to_rdkit(sdf)

        assert Chem.MolToSmiles(rdmol_gro) == Chem.MolToSmiles(rdmol_sdf)


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_sdf_tags(tagged_sdf):

    # store the sdf data property
    sdf_data = tagged_sdf.property("sdf_data")

    # convert to rdkit
    rdmol = sr.convert.to_rdkit(tagged_sdf)

    # convert back to sire
    mol = sr.convert.to_sire(rdmol)

    # get the rdf data property
    rdkit_data = mol.property("rdkit_data")

    # check that the data is the same
    for prop in sdf_data.keys():
        assert prop in rdkit_data.keys()
        assert sdf_data[prop] == rdkit_data[prop]

    # convert back to rdkit
    rdmol2 = sr.convert.to_rdkit(mol)

    # check that the data is the same on the rdkit molecule
    for prop in rdmol.GetPropNames():
        assert rdmol.GetProp(prop) == rdmol2.GetProp(prop)


@pytest.mark.skipif(
    "rdkit" not in sr.convert.supported_formats(),
    reason="rdkit support is not available",
)
def test_rdkit_console_warning_without_gil():
    """
    Make sure that a console warning raised during conversion, which runs
    without the GIL, doesn't hang or abort the interpreter. The conversion
    runs in a separate process, since the failure is a deadlock.
    """
    import os
    import subprocess
    import sys
    import textwrap

    # Hiding MDAnalysis makes bond-order inference of a molecule with dummy
    # atoms fail, so the converter emits a warning.
    script = textwrap.dedent(
        """
        import sys
        sys.modules["MDAnalysis"] = None

        import sire as sr

        mols = sr.morph.link_to_perturbed(sr.load_test_files("merged_molecule.s3"))
        sr.convert.to_rdkit(mols.molecules("property is_perturbable")[0])
        """
    )

    result = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True,
        encoding="utf-8",
        env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        timeout=300,
    )
    assert result.returncode == 0, result.stderr
