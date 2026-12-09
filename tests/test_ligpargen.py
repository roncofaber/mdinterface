"""Unit tests for the LigParGen integration."""

from pathlib import Path
import subprocess

from ase import Atoms
import pytest

from mdinterface import LigParGenError
from mdinterface.externals.ligpargen import run_ligpargen


class TestRunLigParGenFailures:

    def test_missing_executable_raises_actionable_error(self, monkeypatch):
        monkeypatch.setattr("mdinterface.externals.ligpargen.shutil.which", lambda name: None)

        with pytest.raises(LigParGenError, match="executable was not found") as error:
            run_ligpargen(Atoms("NH3"))

        assert "python -m pip install" in str(error.value)
        assert "ligpargen -h" in str(error.value)
        assert "ligpargen.git@ad78036842318f166531be41cfcbc3563d7c5476" in str(error.value)
        assert error.value.tempdir is None

    def test_missing_bossdir_raises_actionable_error(self, monkeypatch, tmp_path):
        monkeypatch.setattr("mdinterface.externals.ligpargen.shutil.which", lambda name: f"/usr/bin/{name}")
        monkeypatch.setattr("mdinterface.config.load_config", lambda: None)
        monkeypatch.delenv("BOSSdir", raising=False)
        monkeypatch.delenv("BOSS_CONTAINER", raising=False)
        monkeypatch.setenv("MDINT_CONFIG_DIR", str(tmp_path))

        with pytest.raises(LigParGenError, match="BOSSdir is not configured") as error:
            run_ligpargen(Atoms("NH3"))

        assert str(tmp_path / "config.ini") in str(error.value)
        assert "BOSS_CONTAINER" not in str(error.value)

        monkeypatch.setenv("BOSS_CONTAINER", "/path/to/boss.sif")
        with pytest.raises(LigParGenError, match="BOSS_CONTAINER key is no longer read"):
            run_ligpargen(Atoms("NH3"))

    def test_missing_openbabel_raises_actionable_error(self, monkeypatch):
        monkeypatch.setattr(
            "mdinterface.externals.ligpargen.shutil.which",
            lambda name: "/usr/bin/ligpargen" if name == "ligpargen" else None,
        )

        with pytest.raises(LigParGenError, match="Open Babel executable") as error:
            run_ligpargen(Atoms("NH3"))

        assert "conda install -c conda-forge openbabel" in str(error.value)
        assert "obabel -V" in str(error.value)

    def test_nonzero_exit_retains_diagnostics(self, monkeypatch, tmp_path):
        workdir = tmp_path / "ligpargen"
        workdir.mkdir()
        monkeypatch.setenv("BOSSdir", "boss-container:latest")
        monkeypatch.setattr("mdinterface.externals.ligpargen.shutil.which", lambda name: f"/usr/bin/{name}")
        monkeypatch.setattr("mdinterface.externals.ligpargen.tempfile.mkdtemp", lambda prefix: str(workdir))

        def unsuccessful(*args, **kwargs):
            raise subprocess.CalledProcessError(17, args[0], output="output", stderr="failure")

        monkeypatch.setattr("mdinterface.externals.ligpargen.subprocess.run", unsuccessful)

        with pytest.raises(LigParGenError, match="return code: 17") as error:
            run_ligpargen(Atoms("NH3"))

        assert error.value.tempdir == str(workdir)
        assert error.value.log_path == str(workdir / "ligpargen.log")
        assert Path(error.value.log_path).read_text() == "STDOUT:\noutput\nSTDERR:\nfailure\n"

    def test_missing_output_retains_diagnostics(self, monkeypatch, tmp_path):
        workdir = tmp_path / "ligpargen"
        workdir.mkdir()
        monkeypatch.setenv("BOSSdir", "boss-container:latest")
        monkeypatch.setattr("mdinterface.externals.ligpargen.shutil.which", lambda name: f"/usr/bin/{name}")
        monkeypatch.setattr("mdinterface.externals.ligpargen.tempfile.mkdtemp", lambda prefix: str(workdir))
        monkeypatch.setattr(
            "mdinterface.externals.ligpargen.subprocess.run",
            lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, stdout="output", stderr=""),
        )

        with pytest.raises(LigParGenError, match="did not create the expected output") as error:
            run_ligpargen(Atoms("NH3"))

        assert error.value.tempdir == str(workdir)
        assert "LigParGen output: output" in str(error.value)
        assert Path(error.value.log_path).exists()


def test_rdkit_input_preserves_formal_charge_and_bonds(tmp_path, monkeypatch):
    from rdkit import Chem
    from mdinterface import Specie

    specie = Specie(smiles='C[N+](C)(C)C', seed=12)
    workdir = tmp_path / 'ligpargen'
    workdir.mkdir()
    monkeypatch.setenv('BOSSdir', 'configured')
    monkeypatch.setattr('mdinterface.externals.ligpargen.shutil.which',
                        lambda name: '/usr/bin/ligpargen' if name == 'ligpargen' else None)
    monkeypatch.setattr('mdinterface.externals.ligpargen.tempfile.mkdtemp', lambda prefix: str(workdir))

    def inspect_input(command, **kwargs):
        mol = Chem.MolFromMolFile(str(workdir / command[2]), removeHs=False)
        assert command[2].endswith('.mol')
        assert Chem.GetFormalCharge(mol) == 1
        assert command[command.index('-c') + 1] == '1'
        assert [a.GetSymbol() for a in mol.GetAtoms()] == specie.atoms.get_chemical_symbols()
        assert mol.GetNumBonds() == specie.to_rdkit().GetNumBonds()
        raise subprocess.CalledProcessError(17, command, output='', stderr='test stop')

    monkeypatch.setattr('mdinterface.externals.ligpargen.subprocess.run', inspect_input)
    with pytest.raises(LigParGenError, match='return code: 17'):
        run_ligpargen(specie.atoms)


def test_output_type_numbers_are_not_kept_as_source_ids(monkeypatch, tmp_path):
    from mdinterface.io.read import read_lammps_data_file
    data = Path(__file__).parent / "data" / "lammps" / "keep_ids.data"
    workdir = tmp_path / "ligpargen"
    workdir.mkdir()
    monkeypatch.setenv("BOSSdir", "boss-container:latest")
    monkeypatch.setattr("mdinterface.externals.ligpargen.shutil.which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr("mdinterface.externals.ligpargen.tempfile.mkdtemp", lambda prefix: str(workdir))

    def write_output(*args, **kwargs):
        (workdir / "ligpargen.lammps.lmp").write_text(data.read_text())
        return subprocess.CompletedProcess(args[0], 0, stdout="", stderr="")

    monkeypatch.setattr("mdinterface.externals.ligpargen.subprocess.run", write_output)
    _, *items = run_ligpargen(read_lammps_data_file(data)[0])
    assert all(item.source_id is None for group in items for item in group)
