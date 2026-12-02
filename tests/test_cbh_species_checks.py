# -*- coding: utf-8 -*-

"""Checks on each computed species (PPE1694 jobs 588/594, 2026-11-13): an
optimization that does not converge is continued once, then flagged and kept out
of the fragment store; a target whose bonds change while it is optimized fails
(dimethyl sulfate became SO2 + CH3OOCH3 at PM6-ORG); a fragment that does so is
flagged and kept out of the store."""

import pytest

pytest.importorskip("rdkit")
pytest.importorskip("seamm_thermochemistry")

from tests.test_cbh_writeback import adding  # noqa: E402,F401
from tests.test_cbh_energy_level import (  # noqa: E402,F401
    ENERGIES,
    FakeEvaluator,
    OFFSET,
    _computed,
    split,
)


def test_an_unconverged_optimization_is_continued(node):
    """The continuation is the driver's (in the same engine session, so the
    Hessian is computed once, at the final structure: 5874, 2026-11-21): `run`
    is called once, asked for one continuation, which is announced."""
    calls = []
    said = []
    node._say_continuing = lambda can, n: said.append((can, n))

    def run(converged):
        def once(continuations=0, on_continue=None):
            calls.append(continuations)
            # The driver: blocks until converged or out of continuations
            for block in range(continuations + 1):
                ok = converged.pop(0)
                if ok or block == continuations:
                    break
                on_continue(200)
            node._last_optimization = {"converged": ok}
            return len(calls)

        return once

    # Converges when continued: one call, converged, the continuation said
    assert node._run_optimization("CCO", run([False, True]), True, 200) == (1, True)
    assert calls == [1] and said == [("CCO", 200)]
    # Still not converged after continuing: flagged
    calls.clear(), said.clear()
    assert node._run_optimization("CCO", run([False, False]), True, 200) == (1, False)
    assert calls == [1] and said == [("CCO", 200)]
    # Converged at once: nothing said
    calls.clear(), said.clear()
    assert node._run_optimization("CCO", run([True]), True, 200) == (1, True)
    assert calls == [1] and said == []
    # Nothing optimized: no continuation asked for; unknown
    calls.clear(), said.clear()
    assert node._run_optimization("CCO", run([True]), False, 200) == (1, None)
    assert calls == [0]

    def silent(**kwargs):
        node._last_optimization = None
        return 7

    assert node._run_optimization("CCO", silent, True, 200) == (7, None)


@pytest.fixture()
def ethanol():
    from molsystem import SystemDB

    db = SystemDB(filename="file:checks?mode=memory&cache=shared")

    def make(name, stretch=0.0):
        system = db.create_system(name=name)
        configuration = system.create_configuration()
        configuration.from_smiles("CCO")
        if stretch:
            xyz = configuration.atoms.get_coordinates(fractionals=False)
            symbols = configuration.atoms.symbols
            o = symbols.index("O")
            xyz[o] = [xyz[o][0] + stretch, xyz[o][1], xyz[o][2]]
            configuration.atoms.set_coordinates(xyz, fractionals=False)
        return configuration

    yield make
    db.close()


def test_a_target_that_changed_fails(node, ethanol):
    result = {"E": 1.0}
    node._check_species("CCO", ethanol("ethanol"), result)  # intact: nothing
    assert "broken" not in result
    with pytest.raises(RuntimeError, match="changed while it was optimized"):
        node._check_species("CCO", ethanol("ethanol", stretch=2.5), {"E": 1.0})


def test_a_fragment_that_changed_is_flagged(node, ethanol):
    result = {"E": 1.0}
    node._check_species("CCO", ethanol("CBH:CCO", stretch=2.5), result)
    assert result["broken"]
    assert node._storable("CCO", result) is False
    assert node._storable("CCO", {"E": 1.0, "converged": False}) is False
    assert node._storable("CCO", {"E": 1.0, "converged": True}) is True
    flags = node._flags(
        {
            "CCO": result,
            "C": {"converged": False},
            "CC": {"converged": True},
            "CF": {},
        }
    )
    assert flags == {
        "CBH unconverged species": "C",
        "CBH changed fragments": "CCO",
        "CBH saddle-point species": "",
        "CBH saddle re-optimized species": "",
    }


def test_unconverged_species_are_flagged_and_not_stored(
    adding, monkeypatch  # noqa: F811
):
    """A fragment whose optimization did not converge fails the rungs that need
    it, and is not written back (the others are)."""
    from seamm_thermochemistry import FragmentStore

    def compute(P, can, generated, system=None, configuration=None, embed=False):
        E = ENERGIES[can] + OFFSET[can]
        result = {"E": E, "ZPE": 10.0, "H0": E + 10.0, "H298": E + 15.0}
        if can == "CF":
            result["converged"] = False
        return result

    monkeypatch.setattr(adding, "_compute_species", compute)
    FakeEvaluator.calls = []
    # CF fails CBH-1, the only rung (Paul, 2026-11-15: fragments at the step limit
    # fail their rungs, as targets fail)
    with pytest.raises(RuntimeError, match="CBH-1: CF did not converge"):
        adding.run_cbh(dict(adding._P))
    with FragmentStore(adding._store) as store:
        species = {
            r[0] for r in store._connect().execute("SELECT species FROM fragment")
        }
    assert "CF" not in species and {"C", "CC", "CCF"} <= species


@pytest.fixture()
def hypervalent():
    """Configurations of BrF3 (T-shaped) and BrF5 (square pyramid, or with two
    basal fluorines almost on top of each other)."""
    from molsystem import SystemDB

    db = SystemDB(filename="file:hypervalent?mode=memory&cache=shared")
    shapes = {
        "BrF3": [
            ("Br", 0.0, 0.0, 0.0),
            ("F", 1.81, 0.0, 0.0),
            ("F", -1.81, 0.0, 0.0),
            ("F", 0.0, 1.72, 0.0),
        ],
        "BrF5": [
            ("Br", 0.0, 0.0, 0.0),
            ("F", 0.0, 0.0, 1.69),
            ("F", 1.77, 0.0, -0.15),
            ("F", -1.77, 0.0, -0.15),
            ("F", 0.0, 1.77, -0.15),
            ("F", 0.0, -1.77, -0.15),
        ],
    }

    def make(name, shape, collapsed=False):
        atoms = list(shapes[shape])
        if collapsed:
            atoms[3] = ("F", 1.60, 0.30, -0.15)
        system = db.create_system(name=name)
        configuration = system.create_configuration()
        configuration.atoms.append(
            symbol=[a[0] for a in atoms],
            x=[a[1] for a in atoms],
            y=[a[2] for a in atoms],
            z=[a[3] for a in atoms],
        )
        return configuration

    yield make
    db.close()


def test_a_hypervalent_target_is_checked_not_failed(node, hypervalent, capsys):
    """RDKit's valence rules refuse FBr(F)F and FBr(F)(F)(F)F; the structure is
    checked as written, with a note, not failed (halogen H4, ChemAI 6103)."""
    for can, shape in (("FBr(F)F", "BrF3"), ("FBr(F)(F)(F)F", "BrF5")):
        result = {"E": 1.0}
        node._check_species(can, hypervalent(shape, shape), result)
        assert "broken" not in result
        assert "relaxed" in result["hypervalent"]
        assert node._storable(can, result) is False  # not stored, for now
    # ligands on top of each other are still caught
    with pytest.raises(RuntimeError, match="changed while it was optimized"):
        node._check_species(
            "FBr(F)(F)(F)F", hypervalent("BrF5 collapsed", "BrF5", True), {"E": 1.0}
        )


class _Rendered:
    """A configuration whose structure renders as a given SMILES."""

    def __init__(self, smiles):
        self.smiles = smiles

    def to_smiles(self, **kwargs):
        return self.smiles


@pytest.mark.parametrize(
    "smiles, charge",
    [
        ("FClF", 0),  # ClF2, forms the post-ORCA structure may take
        ("F[Cl]F", 0),
        ("O=Cl=O", 0),  # ClO2
        ("[O][Cl+][O-]", 0),
        ("O=Cl(=O)=O", 0),  # ClO3
        ("[O][Cl+2]([O-])[O-]", 0),
        ("[F-].O=Cl=O", -1),  # FClO2-
    ],
)
def test_target_smiles_of_hypervalent_radicals(smiles, charge):
    """The parity of the unpaired electrons is that of the electrons, not of
    RDKit's radicals (none on a hypervalent centre): these doublets pass, and as
    singlets they fail (halogen H4, 2026-12-02)."""
    from thermochemistry_step.cbh_approach import CBHApproach

    assert CBHApproach._target_smiles(_Rendered(smiles), charge, 2) == smiles
    with pytest.raises(RuntimeError, match="electrons"):
        CBHApproach._target_smiles(_Rendered(smiles), charge, 1)


def test_target_smiles_still_refuses_a_radical_rendered_as_an_anion():
    from thermochemistry_step.cbh_approach import CBHApproach

    with pytest.raises(RuntimeError, match="charge -1"):
        CBHApproach._target_smiles(_Rendered("[CH2-]C"), 0, 2)


def test_the_guard_uses_the_computed_multiplicity(node, hypervalent):
    """The guard checks the multiplicity the species was computed at, and notes
    where the SMILES route's ground state differs (the record's wins)."""
    from molsystem import SystemDB

    db = SystemDB(filename="file:carbyne?mode=memory&cache=shared")
    configuration = db.create_system(name="CF").create_configuration()
    configuration.atoms.append(
        symbol=["C", "F"], x=[0.0, 1.27], y=[0.0, 0.0], z=[0.0, 0.0]
    )
    configuration.charge = 0
    configuration.spin_multiplicity = 2
    result = {"E": 1.0}
    node._check_species("[C]F", configuration, result)  # a doublet: fine, no note
    assert "broken" not in result and "hypervalent" not in result
    configuration.spin_multiplicity = 4
    result = {"E": 1.0}
    node._check_species("[C]F", configuration, result)  # computed as a quartet
    assert "broken" not in result and "hypervalent" not in result
    configuration.spin_multiplicity = 1  # the wrong parity fails
    with pytest.raises(RuntimeError, match="multiplicity 1"):
        node._check_species("[C]F", configuration, {"E": 1.0})
    db.close()
