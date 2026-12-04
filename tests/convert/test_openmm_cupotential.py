import os

import pytest

import sire as sr


def _has_cupotential_library():
    library = os.path.join(
        os.path.dirname(sr.__file__), "legacy", "Convert", "libSireOpenMMNvidia.so"
    )
    if not os.path.exists(library):
        return False

    try:
        import nv_openmm_plugin  # noqa: F401
    except Exception:
        return False

    return True


def _has_cuda():
    try:
        import openmm

        openmm.Platform.getPlatformByName("CUDA")
    except Exception:
        return False

    return True


has_cupotential_library = _has_cupotential_library()
has_cupotential = has_cupotential_library and _has_cuda()


@pytest.mark.skipif(has_cupotential_library, reason="cuPotential support is available")
def test_cupotential_unavailable(ala_mols):
    """Requesting cuPotential without it raises an error, and Sire works otherwise."""
    mols = ala_mols.clone()

    kwargs = dict(cutoff_type="pme", cutoff="9 A", constraint="none", platform="cpu")

    with pytest.raises(Exception, match="could(n't| not) be loaded"):
        mols.dynamics(map={"use_cupotential": True}, **kwargs)

    mols.dynamics(**kwargs).current_potential_energy()


@pytest.mark.skipif(not has_cupotential, reason="Requires cuPotential and CUDA")
def test_cupotential_lambda_energies(merged_zan_ose):
    """cuPotential's nonbonded force is used and the lambda lever updates it."""
    mols = sr.morph.link_to_reference(merged_zan_ose.clone())

    lambdas = [0.25, 0.5, 0.75]

    def energies(use_cupotential):
        d = mols.dynamics(
            cutoff_type="pme",
            cutoff="9 A",
            constraint="none",
            platform="cuda",
            precision="mixed",
            lambda_value=0.5,
            map={"use_cupotential": use_cupotential},
        )

        names = [f.getName() for f in d.context().getSystem().getForces()]
        assert ("CuPotentialNonbondedForce" in names) == use_cupotential

        result = []
        for lam in lambdas:
            d.set_lambda(lam)
            result.append(d.current_potential_energy().to("kJ mol-1"))
        return result

    stock = energies(False)
    nv = energies(True)

    # Prolate electrostatics differ slightly from PME, but the lambda dependence agrees.
    for e_stock, e_nv in zip(stock, nv):
        assert e_nv == pytest.approx(e_stock, rel=1e-4)

    mid = lambdas.index(0.5)
    for i in range(len(lambdas)):
        assert nv[i] - nv[mid] == pytest.approx(stock[i] - stock[mid], abs=0.5)
