"""Active copies in the compartment of each signed Human-GEM reaction.

The stock, synthesis and retirement of a measured chain all belong to
Program. An individually tracked chain uses its actual amount. A member
of a bulk cohort follows that cohort's current multiplicative change.
Activity scaling does not remove or create protein.
"""
from dataclasses import dataclass
import re

import numpy as np

from . import routes
from .network import J, NAMES, network
from .residues import MOLECULES_PER_FMOL, members

# Selected HeLa gene products within the upstream ORs. No extra credit for
# other candidates with missing abundance. Shared enzymes use one budget
# across every selected path. Marginal alternatives below are scenarios.
GROUP = {
    **{i: "LAT1" for i in routes.LAT.values()},
    **{i: "SNAT" for i in routes.SNAT.values()},
    **{abs(i): "LAT3" for i in routes.FACILITATED.values()},
    5084: "LAT3", 4931: "xCT", 5068: "CAT", 5071: "CAT",
    5328: "EAAT", 5330: "EAAT", 4926: "MPC", 4954: "CTL",
    3839: "PHGDH", 3931: "TXNRD1", 3995: "TXNRD1", 3977: "PPA1",
    4412: "ADSL", 4002: "AK1", 11398: "DUT",
    **{i: "RNR" for i in (4612, 4615, 4619, 4621)},
    **{i: "NME" for i in (4006, 4016, 4028, 4044, 4570, 4635, 4670, 4673)},
}
# For RNR use the annotated cytosolic conjunction, including RRM2B.
# Its interpretation as a strict stoichiometric requirement is uncertain.
COMPLEX = {"MPC": ("MPC1", "MPC2"), "RNR": ("RRM1", "RRM2", "RRM2B", "TXN")}
ALTERNATIVES = {
    "LAT3": ("SLC43A1",), "CAT": ("SLC7A1",), "EAAT": ("SLC1A3",),
    "SNAT": ("SLC38A1", "SLC38A2"), "CTL": ("SLC44A1", "SLC44A2"),
    "NME": ("NME1", "NME2"),
}
# Effective s^-1 per available whole chain. Multiply by two to obtain
# the nominal per-active-site value with the assumed 50% competent fraction.
# All are replaceable capacity assumptions, not purified kcat measurements.
# About 0.65e6 LAT1 light chains x 10/s gives 39 fmol/cell/h SHARED among
# seven substrates. Compare Soma HeLa exchange, Johnson HeLa MeAIB and
# borrowed LAT1 affinities in calibration/hela/human_gem/transport_data/.
# The SNAT budget includes actual HeLa Gln influx, before charging any
# competing substrate. MPC also has to serve host pyruvate oxidation.
EFFECTIVE = dict(
    LAT1=10., LAT3=15., xCT=20., CAT=55., SNAT=30., EAAT=25., CTL=25.,
    MPC=300., GPT2=40., RNR=50., RPIA=25., ALDH18A1=10., CTPS=10.,
)
ACTIVE_FRACTION = 0.5


@dataclass(frozen=True)
class Group:
    family: str
    genes: tuple[str, ...]
    copies: tuple[float, ...]
    kind: str
    nominal_s: float
    reactions: tuple[str, ...]
    unquantified: tuple[str, ...]


class Enzymes:
    """Compute all active site amounts by one sparse map from the host."""

    def __init__(self, program):
        gem = network()
        gene_of = {m.gene: m for m in members() if ";" not in m.gene}
        # Explicit genes can have older frozen symbols. Accession ownership
        # is authoritative, as in expression.cohorts.
        for m in members():
            if m.cohort in program.genes:
                gene_of[m.cohort] = m
        self.groups = []
        steps = {}
        definitions = {}
        for i, rid in enumerate(gem.id):
            n = int(rid[3:])
            if not np.any(gem.paths[i, :J["SNAT_Q"]]):
                continue  # host-owned GLS and nominal net Q transport
            rule = gem.reactions[rid]["symbols"]
            if not rule and n not in GROUP:
                # MAR03820 is spontaneous. MAR05126 has no carrier in the
                # source. Assume rapid matrix export, record the open PMF.
                continue
            possible = tuple(re.findall(r"\b[A-Z][A-Z0-9]+\b", rule))
            family = GROUP.get(n, "/".join(sorted(possible)))
            chosen = ALTERNATIVES.get(family, COMPLEX.get(family, ()))
            if family in ("LAT1", "xCT"):
                chosen = ("SLC7A5" if family == "LAT1" else "SLC7A11", "SLC3A2")
            if not chosen:
                chosen = (family,) if family in GROUP.values() else possible
            if family not in ("SNAT", "DUT") and set(chosen) - set(possible):
                raise ValueError(f"Gene selection outside Human-GEM rule: {rid}")
            if family in definitions and set(definitions[family]) != set(chosen):
                raise ValueError(f"Ambiguous allocation of {family}")
            definitions[family] = chosen
            steps.setdefault(family, []).append(i)
        # No silent zero-capacity gene assignment. All selected obligatory
        # subunits have a measured/proxy abundance in this HeLa panel.
        index = {name: j for j, name in enumerate(program.names)}
        coeff = []
        self.names = tuple(steps)
        self.usage = np.zeros((len(steps), len(NAMES)))
        self.special = {}
        for k, (name, indices) in enumerate(steps.items()):
            wanted = definitions[name]
            genes = tuple(g for g in wanted if g in gene_of)
            missing = tuple(g for g in wanted if g not in gene_of)
            joint = name in COMPLEX or name in ("LAT1", "xCT")
            if not genes or (joint and missing):
                raise ValueError(f"Need an explicit estimate for {name}")
            rows = np.zeros((len(genes), len(index)))
            for a, g in enumerate(genes):
                m = gene_of[g]
                i = index[m.cohort]
                rows[a, i] = (program.chains[i] if m.cohort in program.genes
                              else m.copies * program.c.size_scale)
            # Shared SLC3A2 heavy chain is divided once below.
            if joint or name == "SNAT":
                self.special[name] = (k, rows)
            coeff.append(rows.sum(axis=0))
            nominal = EFFECTIVE.get(name, 50. if name == "CHKA/CHKB" else 10.) / ACTIVE_FRACTION
            self.groups.append(Group(
                name, genes, tuple(rows.sum(axis=1)), "and" if joint else "or", nominal,
                tuple(gem.id[i] for i in indices), missing,
            ))
            self.usage[k] = np.abs(gem.paths[indices]).sum(axis=0)
        self.weights = np.array(coeff) * ACTIVE_FRACTION
        self.k = np.array([g.nominal_s for g in self.groups]) * 3600 / MOLECULES_PER_FMOL
        self.i = {name: i for i, name in enumerate(self.names)}

    def active(self, protein, activity):
        live = np.maximum(protein, 0.0) * activity
        sites = self.weights @ live
        for name in COMPLEX:
            i, rows = self.special[name]
            sites[i] = np.min(rows @ live) * ACTIVE_FRACTION
        # Two heterodimers cannot share the same heavy chain at once.
        # Give the smaller xCT pool priority and offer the remaining
        # 4F2hc to LAT1. This is an assumed instantaneous assembly rule.
        il, lat = self.special["LAT1"]
        ix, xct = self.special["xCT"]
        light, heavy = lat @ live * ACTIVE_FRACTION
        sites[ix] = min(heavy, xct[0] @ live * ACTIVE_FRACTION)
        sites[il] = min(light, max(0., heavy - sites[ix]))
        return sites, self.special["SNAT"][1][1] @ live * ACTIVE_FRACTION
