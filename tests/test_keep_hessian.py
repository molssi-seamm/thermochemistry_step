# -*- coding: utf-8 -*-

"""Thermochemistry keeps each species' Hessian (Paul 2026-11-26):
hessians/<SMILES>.hessian.npz in the step's directory and the property
hessian file#Thermochemistry#<model>."""

import fnmatch
import types

import numpy as np
import pytest
from ase import Atoms
from ase.vibrations import VibrationsData

from seamm_exec.hessian import frequencies, load_hessian
from seamm_util import Q_
from thermochemistry_step import cbh_approach
from thermochemistry_step.cbh_approach import CBHApproach


class Properties(dict):
    """A stand-in for molsystem's configuration properties: get() returns
    {name: {"value": ...}}, as molsystem's does."""

    def exists(self, name):
        return name in self

    def add(self, name, _type, units=None, description=None):
        self[name] = {"value": None}

    def put(self, name, value):
        self[name] = {"value": value}

    def get(self, pattern="*", match="glob"):
        if match == "exact":
            return {pattern: self[pattern]} if pattern in self else {}
        return {k: v for k, v in self.items() if fnmatch.fnmatchcase(k, pattern)}

    def units(self, name):
        return None


def _h2_vibrations():
    atoms = Atoms("H2", positions=[[0, 0, 0], [0.74, 0, 0]])
    H = np.zeros((6, 6))
    H[0, 0] = H[3, 3] = 0.5
    H[0, 3] = H[3, 0] = -0.5
    H_ev = Q_(H, "hartree/bohr**2").m_as("eV/Å**2")
    return VibrationsData(atoms, H_ev.reshape(2, 3, 2, 3))


def test_the_species_hessian_is_kept(tmp_path):
    root = tmp_path / "job"
    step = root / "3"
    step.mkdir(parents=True)
    atoms = Atoms("H2", positions=[[0, 0, 0], [0.74, 0, 0]])
    k = 0.5  # E_h/bohr^2 along the bond
    H = np.zeros((6, 6))
    H[0, 0] = H[3, 3] = k
    H[0, 3] = H[3, 0] = -k
    H_ev = Q_(H, "hartree/bohr**2").m_as("eV/Å**2")
    me = types.SimpleNamespace(
        _vibrations=VibrationsData(atoms, H_ev.reshape(2, 3, 2, 3)),
        _species_directory=lambda: step,
        flowchart=types.SimpleNamespace(root_directory=root),
        model="ORCA:CMP@R2SCAN-3C",
        _fd_info=None,
        _hessian_check={"errors": [0.001, 0.002, 0.001]},
    )
    properties = Properties()
    properties.put("frequency fingerprint#Thermochemistry#ORCA:CMP@R2SCAN-3C", "fp")
    configuration = types.SimpleNamespace(
        properties=properties, charge=0, spin_multiplicity=1
    )
    relative = CBHApproach._save_species_hessian(
        me, configuration, "[H][H]", "analytic"
    )
    assert relative == "3/hessians/[H][H].hessian.npz"
    assert properties["hessian file#Thermochemistry#ORCA:CMP@R2SCAN-3C"] == {
        "value": relative
    }
    data = load_hessian(root / relative)
    assert np.allclose(data["hessian"], H)
    assert data["symbols"] == ["H", "H"]
    info = data["info"]
    assert info["route"] == "analytic" and info["settings"] == "fp"
    assert info["species"] == "[H][H]" and info["check"]["errors"][1] == 0.002
    # the frequencies from the file are the species' own
    nu = frequencies(data["hessian"], data["masses"])
    assert abs(nu.max() - max(me._vibrations.get_frequencies().real)) < 0.5


def test_keeping_never_fails_the_species(tmp_path):
    me = types.SimpleNamespace(
        _vibrations=object(),  # not a VibrationsData
        _species_directory=lambda: tmp_path,
        flowchart=None,
        model="m",
    )
    configuration = types.SimpleNamespace(
        properties=Properties(), charge=0, spin_multiplicity=1
    )
    assert CBHApproach._save_species_hessian(me, configuration, "C", "x") is None


def test_without_the_property_the_engine_record_gives_the_key(tmp_path):
    """The harmonic thermochemistry of one structure stores no frequency
    fingerprint property: the analytic Hessian's record gives it; the geometry
    fingerprint is the stored geometry's; a broken Hessian is listed."""
    from seamm_util.fingerprint import geometry_fingerprint

    atoms = Atoms("H2", positions=[[0, 0, 0], [0.74, 0, 0]])
    H = np.zeros((6, 6))
    H[0, 0] = H[3, 3] = 0.5
    H[0, 3] = H[3, 0] = -0.5
    H_ev = Q_(H, "hartree/bohr**2").m_as("eV/Å**2")
    record = {"fingerprint": "sha256:6b46", "version": "6.1.1"}
    me = types.SimpleNamespace(
        _vibrations=VibrationsData(atoms, H_ev.reshape(2, 3, 2, 3)),
        _species_directory=lambda: tmp_path,
        flowchart=types.SimpleNamespace(root_directory=tmp_path),
        model="ORCA:CMP@R2SCAN-3C",
        _fingerprints={"hessian": record, "energy": {"fingerprint": "e"}},
        _hessian_refusal=lambda: "a frequency of 9999 cm^-1",
    )
    configuration = types.SimpleNamespace(
        properties=Properties(), charge=0, spin_multiplicity=1
    )
    relative = CBHApproach._save_species_hessian(
        me, configuration, "structure", "analytic"
    )
    info = load_hessian(tmp_path / relative)["info"]
    assert info["settings"] == "sha256:6b46"
    assert info["calculation"] == record
    assert info["geometry fingerprint"] == geometry_fingerprint(
        [1, 1], [[0, 0, 0], [0.74, 0, 0]]
    )
    assert info["refused"] == "a frequency of 9999 cm^-1"


def test_the_steps_frequencies_and_zpe_go_in_the_record(tmp_path):
    atoms = Atoms("H2", positions=[[0, 0, 0], [0.74, 0, 0]])
    H = np.zeros((6, 6))
    H[0, 0] = H[3, 3] = 0.5
    H[0, 3] = H[3, 0] = -0.5
    H_ev = Q_(H, "hartree/bohr**2").m_as("eV/Å**2")
    me = types.SimpleNamespace(
        _vibrations=VibrationsData(atoms, H_ev.reshape(2, 3, 2, 3)),
        _species_directory=lambda: tmp_path,
        flowchart=types.SimpleNamespace(root_directory=tmp_path),
        model="m",
    )
    configuration = types.SimpleNamespace(
        properties=Properties(), charge=0, spin_multiplicity=1
    )
    extra = {"vibrational frequencies": [4401.123456789], "ZPE": 26.3274512}
    relative = CBHApproach._save_species_hessian(
        me, configuration, "structure", "analytic", extra=extra
    )
    info = load_hessian(tmp_path / relative)["info"]
    assert info["frequencies (cm^-1)"] == [4401.123456789]
    assert info["ZPE (kJ/mol)"] == 26.3274512


def test_a_structure_carrying_the_fingerprint_keeps_its_hessian(tmp_path):
    """Jobs 6134/6135 (2026-12-04): structures from pm8-data records carry the
    frequency fingerprint property. Reading it raised KeyError 'value', so no
    Hessian was kept. It is kept now, with the structure's own fingerprint, in a
    real molsystem configuration."""
    pytest.importorskip("rdkit")
    from molsystem import SystemDB

    model = "ORCA:DFT@PBE0-D4/def2-TZVPP"
    name = f"frequency fingerprint#Thermochemistry#{model}"
    db = SystemDB(filename=f"file:{tmp_path / 'seamm.db'}")
    system = db.create_system(name="H2", make_current=True)
    configuration = system.create_configuration(name="initial", make_current=True)
    configuration.from_smiles("[H][H]")
    configuration.properties.add(name, "str", noerror=True)
    configuration.properties.put(name, "sha256:carried")
    me = types.SimpleNamespace(
        _vibrations=_h2_vibrations(),
        _species_directory=lambda: tmp_path,
        flowchart=types.SimpleNamespace(root_directory=tmp_path),
        model=model,
        _fingerprints={"hessian": {"fingerprint": "sha256:engine"}},
    )
    relative = CBHApproach._save_species_hessian(
        me, configuration, "[H][H]", "analytic"
    )
    assert relative is not None
    assert not getattr(me, "_hessians_not_kept", None)
    info = load_hessian(tmp_path / relative)["info"]
    assert info["settings"] == "sha256:carried"
    assert configuration.properties.get(
        f"hessian file#Thermochemistry#{model}", match="exact"
    )


def test_a_hessian_not_kept_is_reported_in_job_out(tmp_path, caplog):
    """Keeping a Hessian never fails the species, but a failure is printed and
    counted for the step's summary, not only logged."""
    printed = []
    printer = cbh_approach.printer
    original = printer.important
    printer.important = lambda text, *a, **k: printed.append(str(text))
    try:
        me = types.SimpleNamespace(
            _vibrations=object(),  # not a VibrationsData
            _species_directory=lambda: tmp_path,
            flowchart=None,
            model="m",
        )
        configuration = types.SimpleNamespace(
            properties=Properties(), charge=0, spin_multiplicity=1
        )
        assert CBHApproach._save_species_hessian(me, configuration, "C{1}", "x") is None
        assert [can for can, _ in me._hessians_not_kept] == ["C{1}"]
        assert any("Hessian of C{1} was NOT kept" in line for line in printed)
        CBHApproach._report_hessians_not_kept(me)
        assert any("1 Hessian(s) were NOT kept" in line for line in printed)
    finally:
        printer.important = original


def test_the_cbh_route_keeps_the_hessian_after_storing_fingerprints(tmp_path):
    """The Model Chemistry route of CBH (_compute_species_mc) stores the
    fingerprints, frequency fingerprint included, on the configuration and then
    keeps the Hessian. From 2026.11.26.1 to 2026.12.5 reading that property failed,
    so no species computed this way kept its Hessian (jobs 6138, 6139)."""
    pytest.importorskip("rdkit")
    from molsystem import SystemDB

    class Step(CBHApproach):
        def _check_prediction(self, *args, **kwargs):
            pass  # the prediction self-check is not what is tested here

    model = "ORCA:DFT@PBE0-D4/def2-TZVPP"
    step = Step()
    step.model = model
    step.directory = str(tmp_path / "3")
    step.flowchart = types.SimpleNamespace(root_directory=tmp_path)
    step._vibrations = _h2_vibrations()
    step._frequency_correction_tag = "scaled"
    step._fingerprints = {
        "energy": {"fingerprint": "sha256:energy", "version": "6.1.1"},
        "hessian": {"fingerprint": "sha256:hessian", "version": "6.1.1"},
    }
    db = SystemDB(filename=f"file:{tmp_path / 'seamm.db'}")
    system = db.create_system(name="H2", make_current=True)
    configuration = system.create_configuration(name="initial", make_current=True)
    configuration.from_smiles("[H][H]")

    step._store_fingerprints(configuration, "analytic", "[H][H]")
    name = f"frequency fingerprint#Thermochemistry#{model}"
    assert configuration.properties.exists(name)
    relative = step._save_species_hessian(configuration, "[H][H]", "analytic")

    assert relative == "3/hessians/[H][H].hessian.npz"
    assert not getattr(step, "_hessians_not_kept", None)
    info = load_hessian(tmp_path / relative)["info"]
    assert info["settings"] == "sha256:hessian+scaled"
    assert info["calculation"]["fingerprint"] == "sha256:hessian"
