"""The complete Human-GEM v2.2.0 sparse matrix, bounds and catalytic alternatives.

Every release column has a forward variable, including closed columns.
Reverse directions and gene alternatives get separate nonnegative
variables, which sum back to the original signed MAR column.
"""

import ast
import csv
import gzip
import hashlib
import io
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import product

import numpy as np
from scipy.io import loadmat
from scipy.sparse import csc_matrix, csr_matrix

from .genome_input import DIGEST, SOURCE
from .units import MOLECULES_PER_FMOL as F
from .units import H


@lru_cache(maxsize=None)
def complexes(rule):
    """Catalytic choices in an AND / OR rule. Never evaluate upstream code."""

    def parse(node):
        if isinstance(node, ast.Name):
            return (frozenset((node.id,)),)
        if not isinstance(node, ast.BoolOp):
            raise ValueError(f"Unexpected Human-GEM rule {rule}")
        children = [parse(child) for child in node.values]
        if isinstance(node.op, ast.Or):
            return tuple(k for child in children for k in child)
        return tuple(frozenset().union(*opts) for opts in product(*children))

    if not rule:
        return ((),)
    return tuple(sorted(set(tuple(sorted(g)) for g in parse(ast.parse(rule, mode="eval").body))))


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


@dataclass(frozen=True)
class Choice:
    reaction: int
    sign: int
    genes: tuple
    borrowed: int
    assays: tuple


def model_rates():
    # Human-specific ecHumanGEM 1.5.0, CC BY 4.0. Unknown original assay
    # quality. Accept only a matching complex and signed stoichiometry.
    # See genome_data/turnover/ for source units and scale changes.
    rates = defaultdict(dict)
    path = SOURCE / "turnover/ecmodel_assignments.csv.gz"
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f):
            if row["status"] == "transferable":
                key = (
                    row["target_reaction"],
                    int(row["target_direction"]),
                    row["source_reaction"],
                )
                rates[key][row["ensembl"]] = float(row["target_kcat_s_inv"])
    table = {}
    for (rid, sign, _), terms in rates.items():
        key = (rid, sign, tuple(sorted(terms)))
        for g, k in terms.items():
            # If an upstream isozyme choice was duplicated, retain the
            # slower turnover for this exact subunit and direction.
            table[key, g] = min(k, table.get((key, g), k))
    return table


class Source:
    def __init__(self):
        raw = (SOURCE / "Human-GEM.mat").read_bytes()
        if hashlib.sha256(raw).hexdigest() != DIGEST:
            raise ValueError("Expected pinned Human-GEM v2.2.0")
        data = loadmat(io.BytesIO(raw), simplify_cells=True)["humanGEM"]
        self.original = csc_matrix(data["S"])
        self.ids = tuple(data["rxns"])
        self.mids = tuple(data["mets"])
        self.formulas = tuple(v if isinstance(v, str) else "" for v in data["metFormulas"])
        self.charges = data["metCharges"]
        self.rx = {k: i for i, k in enumerate(self.ids)}
        self.met = {k: i for i, k in enumerate(self.mids)}
        self.chemistry = tuple(
            f"{name}[{mid[-1]}]" for name, mid in zip(data["metNames"], self.mids, strict=True)
        )
        self.by_name = {k: i for i, k in enumerate(self.chemistry)}
        if len(self.by_name) != len(self.mids):
            raise ValueError("A name and compartment must identify a unique chemical")
        self.names = tuple(data["rxnNames"])
        self.systems = tuple(str(s) for s in data["subSystems"])
        self.lb = data["lb"]
        self.ub = data["ub"]
        if np.any(self.lb > 0) or np.any(self.ub < 0):
            raise ValueError("Unexpected compulsory release flux")
        self.genes = tuple(data["genes"])
        self.symbol = dict(zip(self.genes, data["geneShortNames"], strict=True))
        self.rules = tuple(r if isinstance(r, str) else "" for r in data["grRules"])
        self.groups = tuple(complexes(s) for s in self.rules)
        self.measurements = {r["ensembl"]: r for r in read_csv(SOURCE / "genes/stocks.csv")}
        self.mapping = {r["ensembl"]: r for r in read_csv(SOURCE / "genes/mapping.csv")}
        if set(self.mapping) != set(self.genes):
            raise ValueError("Genome gene map is incomplete")
        self.exchanges = {}
        for j, sub in enumerate(self.systems):
            if sub == "Exchange/demand reactions":
                column = self.original[:, j]
                if (
                    column.nnz != 1
                    or column.data[0] != -1
                    or self.mids[column.indices[0]][-1] != "e"
                ):
                    raise ValueError(f"Unrecognized exchange {self.ids[j]}")
                self.exchanges[column.indices[0]] = j
        self.kcat = model_rates()

    def column(self, rid):
        col = self.original[:, self.rx[rid]]
        return {self.mids[i]: v for i, v in zip(col.indices, col.data, strict=True)}


@lru_cache(maxsize=1)
def source():
    return Source()


class Sites:
    """One occupancy budget per protein across directions and compartments.

    Selected host families retain their established kinetics, expression
    and intervention multipliers. Other genes receive one row even when
    different organelles or alternative complexes use the same protein.
    """

    def __init__(self, enzyme, policy):
        s = source()
        self.offset = len(enzyme.groups)
        self.owner = []
        self.genes = s.genes
        self.names = tuple(f"{s.symbol[g]} [{g}]" for g in self.genes)
        self.sites = np.empty(len(s.genes))
        # Split an assumed part of the existing unassigned 25 pg over
        # unresolved entries. Reference 50 kDa per unknown; no extra
        # synthesis, no assertion that all are detectable in this line.
        unknown = len(s.genes) - len(s.measurements)
        prior = policy.unassigned_enzymes * 25 * 6.02214076e11 / (unknown * 50000.0)
        for k, g in enumerate(s.genes):
            measured = s.measurements.get(g)
            if measured:
                self.sites[k] = float(measured["reference_copies"])
                self.owner.append(measured["owner"])
            else:
                self.sites[k] = prior
                self.owner.append("unassigned")
        # 50% active fraction, a GECKO parameter transfer. The resource
        # unit is fmol of active sites times seconds available per hour.
        self.available = self.sites * (0.5 * H / F)
        gene_index = {g: i + self.offset for i, g in enumerate(s.genes)}
        primary = {r: i for i, g in enumerate(enzyme.groups) for r in g.reactions}
        joint = defaultdict(set)
        for i, group in enumerate(enzyme.groups):
            for symbol in group.genes:
                joint[symbol].add(i)
        # Individual host catalysts without a calibrated residual here
        # remain reserved for their existing owner (e.g. GOT2 and the
        # malate-aspartate shuttle). The kinetic families with known
        # residuals use the shared rows instead. No additional copies.
        self.reserved = tuple(
            i
            for i, g in enumerate(s.genes)
            if self.owner[i] == s.symbol[g] and s.symbol[g] not in joint
        )
        self.available[list(self.reserved)] = 0.0
        # Perturb the existing free catalytic fraction only. Alter a
        # whole complex by changing one limiting subunit, without
        # changing its stock, synthesis, degradation or co-subunits.
        adjusted = set()
        for item in policy.enzyme_fractions.split(",") if policy.enzyme_fractions else ():
            symbol, amount = item.split("=")
            candidates = [i for i, g in enumerate(s.genes) if symbol in (g, s.symbol[g])]
            if len(candidates) != 1:
                raise ValueError(f"Expected a unique Human-GEM gene for {symbol}")
            i = candidates[0]
            if i in self.reserved or s.symbol[s.genes[i]] in joint:
                raise ValueError(f"{symbol} already has a host or kinetic activity control")
            if i in adjusted or not 0.0 <= float(amount) <= 1.0:
                raise ValueError("Specify each catalytic fraction once in [0,1]")
            adjusted.add(i)
            self.available[i] *= float(amount)

        # Use the documented enzyme assignment on three ER reactions
        # while keeping all original alternatives and gene rules intact.
        # DPM1/2/3 make the donor (PMC212771). ALG9 adds mannoses 7 and
        # 9 (PMID 15148656), ALG12 adds mannose 8 (PMC11846398).
        curated = {"MAR07271": "DPM1", "MAR07275": "ALG9", "MAR07276": "ALG12"}
        self.unassigned_choices = []

        records = []
        rows, cols, costs, risk = [], [], [], []
        for j, rid in enumerate(s.ids):
            # For a site already assigned by the kinetic layer, use that
            # same selected complex. Do not offer a second isozyme pool.
            choices = ((),) if rid in primary else s.groups[j]
            # Maeda et al. Fig. 7 (PMC212771), human DPM1 stabilized
            # by DPM3 in Lec15. Residual catalysis is about one tenth
            # per DPM1 without DPM2. Reuse exactly the same subunit
            # budgets. Add one local catalyst choice, no new MAR flux.
            pair = None
            if rid == "MAR07271" and policy.dpm_pair and not policy.release_glycan_rules:
                (complete,) = [
                    c for c in choices if {s.symbol[g] for g in c} == {"DPM1", "DPM2", "DPM3"}
                ]
                pair = tuple(g for g in complete if s.symbol[g] != "DPM2")
                choices = (*choices, pair)
            for sign in (1, -1) if s.lb[j] < 0 else (1,):
                for genes in choices:
                    key = (rid, sign, complete if genes == pair else genes)
                    if (
                        not policy.release_glycan_rules
                        and rid in curated
                        and curated[rid] not in {s.symbol[g] for g in genes}
                    ):
                        self.unassigned_choices.append(len(records))
                    terms = {}
                    assays = []
                    borrowed = 0
                    missing = 0
                    if rid in primary:
                        terms[primary[rid]] = 1.0
                    for g in genes:
                        shared = joint.get(s.symbol[g])
                        if shared:
                            # Count a complex once per turnover. A shared
                            # accessory chain outside its selected complex
                            # conservatively spends all its allocated shares.
                            for i in shared:
                                terms[i] = 1.0
                            continue
                        k = s.kcat.get((key, g)) if policy.ecmodel else None
                        kind = ""
                        # Twelve assignments share exactly 2.9e-6/s.
                        # Use human ALG2 5.4/min (PMID 35136180,
                        # purified fusion protein, artificial lipid,
                        # GDP-mannose at 37 C) as a same-class proxy.
                        # Only its corresponding second step is directly
                        # measured. Retain raw rates in a sensitivity.
                        if (
                            policy.glycan_assay
                            and k is not None
                            and k < 3.0e-6
                            and rid
                            in {
                                "MAR07266",
                                "MAR07267",
                                "MAR07268",
                                "MAR07269",
                                "MAR07270",
                                "MAR07271",
                                "MAR07275",
                            }
                        ):
                            k = 5.4 / 60
                            kind = "purified human ALG2" if rid == "MAR07268" else "ALG2 proxy"
                        if policy.glycan_assay and rid == "MAR04158" and sign == 1:
                            # Matched recombinant monomer assay in Chen,
                            # Dundee thesis Table 3-3. See hexosamine/.
                            k = {"UAP1": 0.80, "UAP1L1": 0.09}.get(s.symbol[g], k)
                            kind = "human monomer assay"
                        if policy.glycan_assay and rid == "MAR03944" and sign == 1:
                            # Durrant 2020, Fig 8B, 27.03 U/mg and
                            # 56.94 kDa per human UGP2 chain. See
                            # genome_data/hexosamine for the assay.
                            k = 25.65
                            kind = "human UGP2 assay"
                        if genes == pair:
                            k = (k or policy.unspecified_kcat) * policy.dpm_pair
                            kind = "DPM1/DPM3 residual activity proxy"
                        if kind:
                            assays.append(f"{s.symbol[g]} {kind} {k:.6g}/s")
                        elif k is not None:
                            borrowed += 1
                        missing += int(g not in s.measurements)
                        # One MAR05259 consumes one whole albumin, not one
                        # peptide bond. Apply the per-site assumption to
                        # all 608 hydrolyses of the source's 609-mer.
                        cycles = 608 if rid == "MAR05259" else 1
                        terms[gene_index[g]] = cycles / (k or policy.unspecified_kcat)
                    for i, value in terms.items():
                        rows.append(i)
                        cols.append(len(records))
                        costs.append(value)
                    risk.append((1.0 if not terms else 0.0) + missing * 2.0)
                    records.append(Choice(j, sign, genes, borrowed, tuple(assays)))
        self.choices = tuple(records)
        self.risk = np.array(risk)
        self.reaction = np.array([r.reaction for r in records])
        self.sign = np.array([r.sign for r in records], dtype=float)
        self.cost = csr_matrix(
            (costs, (rows, cols)), shape=(self.offset + len(self.genes), len(records))
        )
        self.incidence = csr_matrix(
            (self.sign, (self.reaction, np.arange(len(records)))),
            shape=(len(s.ids), len(records)),
        )
        self.gross = abs(self.incidence)
        self.s = (s.original @ self.incidence).tocsc()

    def bounds(self, d):
        return self.available * np.array([d.owner_scale[k] for k in self.owner])
