def test_old_module_names_alias_legacy(ala_mols):
    """
    Test that old module names, e.g. Sire.MM, alias the legacy modules, rather
    than loading the extension modules a second time.
    """
    import subprocess
    import sys

    files = ala_mols.property("filenames")
    top = [f for f in files if f.endswith(".top")][0]
    crd = [f for f in files if f.endswith(".crd")][0]

    code = """
import sys
import sire

sire.use_old_api()

from Sire.IO import MoleculeParser
from Sire.MM import CLJAtoms
from Sire.Mol import MolIdx
import sire.legacy.MM

assert sys.modules["Sire.MM"] is sire.legacy.MM
assert "Sire.MM._MM" not in sys.modules

s = MoleculeParser.read(sys.argv[1], sys.argv[2])
sire.legacy.MM.CLJAtoms(s[MolIdx(0)], sire.legacy.MM.CLJAtoms.USE_ATOMIDX)
"""

    result = subprocess.run(
        [sys.executable, "-c", code, top, crd],
        capture_output=True,
        text=True,
        timeout=300,
    )

    assert result.returncode == 0, result.stderr
