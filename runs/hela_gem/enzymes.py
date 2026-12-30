"""Active copies in the compartment of each signed Human-GEM reaction.

The stock, synthesis and retirement of a measured chain all belong to
Program. An individually tracked chain uses its actual amount. A member
of a bulk cohort follows that cohort's current multiplicative change.
Activity scaling does not remove or create protein.
"""

import re
from dataclasses import dataclass

import numpy as np

from . import routes
from .kinetics import turnovers
from .network import NAMES, J, network
from .units import MOLECULES_PER_FMOL

# Selected HeLa gene products within the upstream ORs. No extra credit for
# other candidates with missing abundance. Shared enzymes use one budget
# across every selected path. Marginal alternatives below are scenarios.
GROUP = {
    **{abs(i): "PDC" for i in routes.PDC},
    **{i: "FASN" for i in routes.FASN},
    4139: "MDH1",
    4324: "GCL",
    5145: "FARS",
    **{i: "LAT1" for i in routes.LAT.values()},
    **{abs(i): "LAT1" for choices in routes.COUNTERS.values() for i in choices.values()},
    **{i: "SNAT" for i in routes.SNAT.values()},
    **{i: "SLC1A5" for i in routes.ASCT.values()},
    **{abs(i): "LAT3" for i in routes.FACILITATED.values()},
    5084: "LAT3",
    4931: "xCT",
    5068: "CAT",
    5071: "CAT",
    5328: "EAAT",
    5330: "EAAT",
    4926: "MPC",
    4954: "CTL",
    3839: "PHGDH",
    3931: "TXNRD1",
    3995: "TXNRD1",
    3977: "PPA1",
    4412: "ADSL",
    4404: "TKT",
    4501: "TKT",
    4477: "RPE",
    4002: "AK1",
    11398: "DUT",
    **{i: "RNR" for i in (4612, 4615, 4619, 4621)},
    **{i: "NME" for i in (4006, 4016, 4028, 4044, 4570, 4635, 4670, 4673)},
}
# Preserve the original conjunction in the network data. The working
# reaction uses alternative RRM2 or RRM2B partners for RRM1, following
# human biochemical evidence (PMID 12615712; UniProt P23921).
# Thioredoxin cycles through the selected reductase, never a second source.
# Zdanowicz et al. human PDC (doi:10.1126/sciadv.adn4582). A full
# 48 E2 / 12 E3BP core can carry 48 E1 alpha2-beta2 and 12 E3 dimers.
# The same complex serves the host oxidation and citrate export paths.
PDC_SUBUNITS = {"PDHA1": 96, "PDHB": 96, "DLAT": 48, "PDHX": 12, "DLD": 24}
PDC_RULE = {
    8746: ("PDHA1", "PDHB"),
    20069: ("PDHA1", "PDHB", "DLAT"),
    6412: ("PDHX", "DLAT"),
    6409: ("DLD",),
}
COMPLEX = {
    "FARS": ("FARSA", "FARSB"),
    "GCL": ("GCLC", "GCLM"),
    "PDC": tuple(PDC_SUBUNITS),
    "MPC": ("MPC1", "MPC2"),
    "RNR": ("RRM1", "RRM2", "RRM2B", "TXN"),
}
ALTERNATIVES = {
    "LAT3": ("SLC43A1",),
    "CAT": ("SLC7A1",),
    "EAAT": ("SLC1A3",),
    "SNAT": ("SLC38A1", "SLC38A2"),
    "CTL": ("SLC44A1", "SLC44A2"),
    "NME": ("NME1", "NME2"),
}
# Successive catalytic domains on the same chain operate in series.
# Use a path bottleneck per domain. Different substrate uses at the
# same site (e.g. ADSL, NME, RNR, PPA1 and the carriers) still add.
MULTIDOMAIN = {"FASN", "PDC", "ACACA", "CAD", "UMPS", "GART", "ATIC", "PAICS", "ALDH18A1", "MTHFD1"}
ACTIVE_FRACTION = 0.5


@dataclass(frozen=True)
class Group:
    family: str
    genes: tuple[str, ...]
    copies: tuple[float, ...]
    kind: str
    turnover_s: tuple[float, ...]
    reactions: tuple[str, ...]
    unquantified: tuple[str, ...]


class Catalog:
    """Path use per named enzyme. Rebuildable without any HeLa arrays."""

    def __init__(self, groups):
        self.groups = tuple(groups)
        self.names = tuple(g.family for g in groups)
        self.i = {name: i for i, name in enumerate(self.names)}
        if len(self.i) != len(groups):
            raise ValueError("Duplicate enzyme family")
        gem = network()
        self.usage = np.zeros((len(groups), len(NAMES)))
        for k, g in enumerate(groups):
            demand = np.abs(gem.paths[[gem.id.index(r) for r in g.reactions]])
            self.usage[k] = demand.max(axis=0) if g.family in MULTIDOMAIN else demand.sum(axis=0)


class Enzymes(Catalog):
    """Compute all active site amounts by one sparse map from the host."""

    def __init__(self, program, kinetics="mixed", lars_assay="rapid"):
        from .residues import site_members

        gem = network()
        gene_of = site_members(program)
        groups = []
        steps = {}
        definitions = {}
        for i, rid in enumerate(gem.id):
            n = int(rid[3:])
            if not np.any(gem.paths[i, : J["SNAT_Q"]]):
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
            required = PDC_RULE[n] if family == "PDC" else chosen
            if family not in ("SNAT", "DUT") and set(required) - set(possible):
                raise ValueError(f"Gene selection outside Human-GEM rule: {rid}")
            if family in definitions and set(definitions[family]) != set(chosen):
                raise ValueError(f"Ambiguous allocation of {family}")
            definitions[family] = chosen
            steps.setdefault(family, []).append(i)
        # No silent zero-capacity gene assignment. All selected obligatory
        # subunits have a measured/proxy abundance in this HeLa panel.
        index = {name: j for j, name in enumerate(program.names)}
        coeff, rates = [], []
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
                rows[a, i] = (
                    program.chains[i]
                    if m.cohort in program.genes
                    else m.copies * program.c.size_scale
                )
            # Shared SLC3A2 heavy chain is divided once below.
            if joint or name == "SNAT":
                self.special[name] = (k, rows)
            coeff.append(rows.sum(axis=0))
            kcat = turnovers(name, genes, kinetics)
            if name == "LARS1":
                # Per competent polypeptide. Aminoacylation of tRNA,
                # doi:10.1093/nar/gkq763, Table 2. See charging.py.
                kcat = (0.30 if lars_assay == "slow" else 2.69,)
            rates.append(np.array(kcat) @ rows)
            logic = (
                "RRM1 and (RRM2 or RRM2B) and TXN" if name == "RNR" else "and" if joint else "or"
            )
            groups.append(
                Group(
                    name,
                    genes,
                    tuple(rows.sum(axis=1)),
                    logic,
                    kcat,
                    tuple(gem.id[i] for i in indices),
                    missing,
                )
            )
        super().__init__(groups)
        self.weights = np.array(coeff) * ACTIVE_FRACTION
        self.rate_weights = np.array(rates) * ACTIVE_FRACTION

    def active(self, protein, activity, cd98_competence=1.0):
        live = np.maximum(protein, 0.0) * activity
        sites = self.weights @ live
        per_second = self.rate_weights @ live
        # The LARS1 reference is an upper envelope across all measured
        # chains. Partial competence is a separate activity sensitivity.
        i = self.i["LARS1"]
        sites[i] /= ACTIVE_FRACTION
        per_second[i] /= ACTIVE_FRACTION
        # A (FARSA/FARSB)2 tetramer supplies two nominal charging sites.
        for name in ("MPC", "GCL", "FARS"):
            i, rows = self.special[name]
            sites[i] = np.min(rows @ live) * ACTIVE_FRACTION
            per_second[i] = sites[i] * self.groups[i].turnover_s[0]
        # Optimistic ceiling for the assembled complex. No eligibility
        # haircut on top of the limiting-subunit test. Credit the
        # extension only for capacity left *after* host oxidation.
        i, rows = self.special["PDC"]
        sites[i] = np.min((rows @ live) / tuple(PDC_SUBUNITS.values()))
        per_second[i] = sites[i] * self.groups[i].turnover_s[0]
        # In vitro specific activities refer to different denominators.
        # Constrain throughput by BOTH chain budgets with excess partner.
        # This assumes refill and rapid subunit exchange. Do not multiply
        # a low-abundance beta count by the alpha-specific rate.
        i, rows = self.special["RNR"]
        alpha, beta, repair, txn = rows @ live * ACTIVE_FRACTION
        ka, kb, kr, kt = self.groups[i].turnover_s
        sites[i] = min(alpha, beta + repair, txn)
        per_second[i] = min(alpha * ka, beta * kb + repair * kr, txn * kt)
        # Two heterodimers cannot share the same heavy chain at once.
        # Give the smaller xCT pool priority and offer the remaining
        # 4F2hc to LAT1. This is an assumed instantaneous assembly rule.
        il, lat = self.special["LAT1"]
        ix, xct = self.special["xCT"]
        light, heavy = lat @ live * ACTIVE_FRACTION
        heavy *= cd98_competence
        sites[ix] = min(heavy, xct[0] @ live * ACTIVE_FRACTION)
        sites[il] = min(light, max(0.0, heavy - sites[ix]))
        for i in (il, ix):
            per_second[i] = sites[i] * self.groups[i].turnover_s[0]
        snat2 = self.special["SNAT"][1][1] @ live * ACTIVE_FRACTION
        return sites, per_second * (3600 / MOLECULES_PER_FMOL), snat2
