"""Compile the checked-in Human-GEM columns into unit-consistent path yields."""

import json
import re
from functools import lru_cache

import numpy as np

from . import routes
from .genome_input import BATH_PORTS, CARBON, LOADS, PORTS, SUPPLEMENTS
from .units import AA, DATA

AMINO_NAMES = dict(
    zip(
        AA,
        (
            "alanine",
            "cysteine",
            "aspartate",
            "glutamate",
            "phenylalanine",
            "glycine",
            "histidine",
            "isoleucine",
            "lysine",
            "leucine",
            "methionine",
            "asparagine",
            "proline",
            "glutamine",
            "arginine",
            "serine",
            "threonine",
            "valine",
            "tryptophan",
            "tyrosine",
        ),
        strict=True,
    )
)
# Store extracellular cystine as molecules, not half-cystine. Q uptake
# remains exclusively in the host's existing dynamic medium state.
EXTERNAL = {
    **AMINO_NAMES,
    "CySS": "cystine",
    "Cho": "choline",
    "FA": "palmitate",
    "GSH": "GSH",
    "NH3": "NH3",
}
BATH = tuple(k for k in EXTERNAL if k != "Q") + SUPPLEMENTS
EXT = {s: i for i, s in enumerate(BATH)}
NAMES = tuple(routes.PATHS)
J = {name: j for j, name in enumerate(NAMES)}
TASKS = np.array([J["whole_" + k] for k in LOADS])
TRANSFERS = np.array([J["whole_" + k] for k in PORTS])
NA = len(routes.AMINO)
R = slice(NA, NA + 4)
D = slice(R.stop, R.stop + 4)
PC = J["PC"]
CHARGING = np.array([J["charge_" + k] for k in AA])
REUSE = slice(J["reuseA"], J["reuseU"] + 1)
# Structural A is charged at incorporation. The host retains the only
# dynamic ATP/ADP/AMP pool. The other products have finite inventories.
STORES = (
    "CTP",
    "GTP",
    "UTP",
    "dATP",
    "dCTP",
    "dGTP",
    "dTTP",
    "choline",
    "phosphocholine",
    "CDP-choline",
    "GSH",
)
NR = len(STORES)
RNA_STORE, DNA_STORE = slice(0, 3), slice(3, 7)
CTP, GTP, CHO, PCHO, CDP_CHO, GSH = (
    STORES.index(k) for k in ("CTP", "GTP", "choline", "phosphocholine", "CDP-choline", "GSH")
)
# Dry weight is an independent scenario, not mass of modeled proteins.
# Ambion, Macromolecular Components of E. coli and HeLa Cells, HeLa
# reference table (400 pg dry weight, 300 pg protein, 15 pg DNA):
# https://www.thermofisher.com/us/en/home/references/ambion-tech-support/rna-tools-and-calculators/macromolecular-components-of-e.html
DRY_PG = 400.0


def fmol_h(mmol_gdw_h, dry_pg):
    # 10^-12 g/pg and 10^12 fmol/mmol cancel.
    return mmol_gdw_h * dry_pg


def formula(molecule):
    """Element and charge counts with one explicit lipid specialization.

    Each Human-GEM acyl R represents C15H31 here (16:0 minus carbonyl).
    The final PC-LD pool is thus one C40H80NO8P equivalent. Keep
    the distinct R on the catalytic ACP or tRNA as a conserved moiety.
    """
    result = {"charge": molecule["charge"]}
    raw = molecule["formula"]
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", raw):
        raise ValueError(f"Missing or unsupported formula {raw}")
    for name, number in re.findall(r"([A-Z][a-z]?)(\d*)", raw):
        amount = int(number or 1)
        carrier = (
            "[ACP]" in molecule["name"] or molecule["name"] == "HMA" or "tRNA" in molecule["name"]
        )
        if name == "R" and not carrier:
            result["C"] = result.get("C", 0) + 15 * amount
            result["H"] = result.get("H", 0) + 31 * amount
        else:
            result[name] = result.get(name, 0) + amount
    return result


class Network:
    def __init__(self, source):
        self.meta = source
        self.reactions = source["reactions"]
        self.molecules = source["metabolites"]
        self.id = tuple(self.reactions)
        self.names = tuple(self.molecules)
        self.s = np.zeros((len(self.names), len(self.id)))
        self.paths = np.zeros((len(self.id), len(NAMES)))
        self.lower = np.empty(len(self.id))
        self.upper = np.empty(len(self.id))
        for j, rid in enumerate(self.id):
            entry = self.reactions[rid]
            self.lower[j], self.upper[j] = entry["lb"], entry["ub"]
            for mid, n in entry["stoich"].items():
                self.s[self.names.index(mid), j] = n
        for j, path in enumerate(routes.PATHS.values()):
            for step in path:
                i = self.id.index(routes.identifier(step))
                if (step < 0 and self.lower[i] >= 0) or (step > 0 and self.upper[i] <= 0):
                    raise ValueError(f"Invalid direction {NAMES[j]} {self.id[i]}")
                self.paths[i, j] += np.sign(step)
        self.keys = [m["name"] + "[" + m["compartment"] + "]" for m in self.molecules.values()]
        if len(set(self.keys)) != len(self.keys):
            raise ValueError("Ambiguous metabolite name within a compartment")
        ppi = self.keys.index("PPi[c]")
        self.paths[self.id.index(routes.identifier(routes.PPASE))] = self.s[ppi] @ self.paths
        self.net = self.s @ self.paths
        # The selected PC columns use pool labels instead of chain identities.
        # Locally specialize the two pool inputs to the palmitoyl species.
        # Do not import Human-GEM's unrelated liver lipid composition.
        for donor, pool in (
            ("1-acylglycerol-3P-palm[c]", "1-acylglycerol-3P pool[c]"),
            ("palmitoyl-CoA[c]", "acyl-CoA pool[c]"),
        ):
            if (self.row(donor)[PC], self.row(pool)[PC]) != (1, -1):
                raise ValueError("Unbalanced acyl substitution")
            self.row(donor)[PC] = self.row(pool)[PC] = 0
        composition = [formula(v) for v in self.molecules.values()]
        self.elements = sorted({k for c in composition for k in c})
        self.atoms = np.array([[c.get(k, 0) for c in composition] for k in self.elements])
        for names, matrix in ((self.id, self.s), (NAMES, self.net)):
            residual = self.atoms @ matrix
            if np.any(residual):
                i, j = np.argwhere(residual)[0]
                raise ValueError(f"Unbalanced {self.elements[i]} in {names[j]}")
        self.stores = np.array([self.row(k + "[c]") for k in STORES])
        self.aa = np.array([self.row(name + "[c]") for name in AMINO_NAMES.values()])
        # The host consumes one amino acid and charges ATP to AMP for
        # each residue. Keep the signed columns, but avoid a second pool
        # debit when adding nonprotein sources to gross incorporation.
        if not np.array_equal(self.aa[:, CHARGING], -np.eye(len(AA))):
            raise ValueError("Unexpected aminoacylation substrate")
        self.nonprotein = self.aa.copy()
        self.nonprotein[:, CHARGING] = 0
        self.external = np.zeros((len(BATH), len(NAMES)))
        for a in BATH:
            if a in EXTERNAL:
                self.external[EXT[a]] = -self.row(EXTERNAL[a] + "[e]")
        self.q_in = -self.row("glutamine[e]")
        self.g6p = -self.row("glucose-6-phosphate[c]")
        self.f6p = -self.row("fructose-6-phosphate[c]")
        self.dhap = -self.row("DHAP[c]")
        self.gap = -self.row("D-glyceraldehyde 3-phosphate[c]")
        self.pg3 = -self.row("3-phospho-D-glycerate[c]")
        self.hexose = self.g6p + self.f6p
        self.triose = self.dhap + self.gap
        self.upstream = 2 * self.hexose + self.triose + self.pg3
        self.pyruvate = -self.row("pyruvate[c]")
        self.nadh = self.row("NADH[c]")
        self.nadph = self.row("NADPH[c]")
        self.ribose = self.row("ribose-5-phosphate[c]")
        self.prps = self.paths[self.id.index("MAR04052")]
        expected = np.zeros(len(NAMES))
        expected[R] = expected[D] = 1
        if not np.array_equal(self.prps, expected):
            raise ValueError("Expected one PRPS turnover per new nucleotide")
        expected[[J["ox_R5"], J["nonox_R5"]]] = (-1.0, -3.0)
        if not np.array_equal(-self.ribose, expected):
            raise ValueError("Unexpected ribose-5-phosphate production or use")
        # Forward NNT transports one proton per hydride (mammalian
        # structure, doi:10.1038/s41586-019-1519-2). Assign its gradient
        # cost as a matrix ATP equivalent using ~3.67 H+ per delivered
        # ATP (bovine c8 rotor plus transport, PMC2947889). This is an
        # opportunity cost. Other transport gradients stay in background.
        self.nnt = self.paths[self.id.index("MAR04271")]
        self.gradient = self.nnt / (8 / 3 + 1)
        self.shuttle_use = np.maximum(0.0, -self.row("NADH[m]"))
        self.extra_nadh = np.maximum(0.0, self.row("NADH[m]"))
        if np.any(self.row("NADPH[m]")):
            raise ValueError("Unmatched matrix pyridine nucleotide")
        self.matrix_cost = self.row("ADP[m]") + self.gradient
        # Explicit structural AMP entering transcripts is not an energy
        # by-product. Charge 2 for AMP -> ATP -> RNA, instead of charging
        # that AMP as ATP hydrolysis. The two terms cancel algebraically.
        released_amp = self.row("AMP[c]").copy()
        released_amp[J["rA"]] -= 1
        # The input AMP from RNA loss is structural. One outgoing ADP
        # is the AK byproduct, the other is the RNA precursor with one
        # further activation due. Two equivalents in total, no free AMP.
        released_amp[J["reuseA"]] += 1
        if not (
            np.all(released_amp[CHARGING] == 1.0) and np.all(self.row("ATP[c]")[CHARGING] == -1.0)
        ):
            raise ValueError("Unexpected aminoacylation energy")
        released_amp[CHARGING] = 0.0  # the one AMP already made by host translation
        self.amp_release = released_amp
        self.cyt_cost = self.row("ADP[c]") + 2 * released_amp
        self.cyt_cost[J["rA"]] += 2
        # Effective Na,K-ATPase cost of gradient replacement, 3 Na/ATP.
        # Host SNAT_Q remains part of its pre-existing background cost.
        self.pump = self.row("Na+[c]").copy() / 3
        self.pump[J["SNAT_Q"]] = 0
        self.cyt_cost += self.pump
        self.charge = self.cyt_cost + self.matrix_cost
        self.product = np.array([AA.index(k.split("_")[-1]) for k in routes.AMINO])
        self.yield_aa = self.aa[self.product, np.arange(NA)]
        if np.any(self.yield_aa <= 0):
            raise ValueError("Amino-acid path lacks its stated product")
        # Every other nonzero is a deliberately open/coarse boundary.
        # This explicit list makes leftover intermediates an error.
        ends = {
            "H+",
            "H2O",
            "Pi",
            "Na+",
            "ATP",
            "ADP",
            "AMP",
            "NADH",
            "NAD+",
            "NADP+",
            "NADPH",
            "AKG",
            "NH3",
            "HCO3-",
            "CO2",
            "formate",
            "fumarate",
            "THF",
            "5,10-methylene-THF",
            "ubiquinol",
            "ubiquinone",
            "glucose-6-phosphate",
            "fructose-6-phosphate",
            "ribose-5-phosphate",
            "DHAP",
            "D-glyceraldehyde 3-phosphate",
            "3-phospho-D-glycerate",
            "pyruvate",
            "PC-LD pool",
            "GTP",
            "CTP",
            "UTP",
            *STORES,
            "CMP",
            "GMP",
            "UMP",
            *EXTERNAL.values(),
        }
        # Joins between pathways must close for every assembled job.
        self.fa_balance = self.row("palmitate[c]")
        expected = np.zeros(len(NAMES))
        expected[[J["FASN_FA"], J["FA_entry"], PC]] = [1.0, 1.0, -2.0]
        if not np.array_equal(self.fa_balance, expected):
            raise ValueError("Unbalanced acyl-chain transfer")
        self.formyl = self.row("10-formyl-THF[c]")
        expected = np.zeros(len(NAMES))
        expected[[J["rA"], J["rG"], J["dA"], J["dG"]]] = -2.0
        expected[[J["serine_C1"], J["formate_C1"]]] = 1.0
        if not np.array_equal(self.formyl, expected):
            raise ValueError("Unbalanced formyl transfer")
        # Ribosomes use the charged form and return the same uncharged
        # tRNA immediately on this hour scale. No tRNA is consumed net.
        trna = {name[:-3] for name in self.keys if "tRNA" in name}
        plain = sorted(k for k in trna if k.startswith("tRNA("))
        loaded = sorted((k for k in trna if k not in plain), key=lambda k: k[-5:])
        if len(plain) != len(AA) or [k[-5:] for k in plain] != [k[-5:] for k in loaded]:
            raise ValueError("One tRNA pair expected per amino acid")
        used = np.array([self.row(k + "[c]") for k in plain])
        made = np.array([self.row(k + "[c]") for k in loaded])
        if np.any(used + made) or np.any(made.sum(axis=0)[CHARGING] != 1):
            raise ValueError("tRNA family differs during charging")
        ends.update(trna)
        unexpected = [
            n
            for i, n in enumerate(self.keys)
            if np.any(self.net[i]) and n[:-3] not in ends and n != "10-formyl-THF[c]"
        ]
        if unexpected:
            raise ValueError(f"Unclosed path intermediates: {unexpected}")

        # The final interface columns contain *only projections*. The
        # independent sparse genome matrix supplies their signed values.
        # Keep the exact metabolic matrices intact for the two ledgers.
        self.nadh, self.nadph = self.nadh.copy(), self.nadph.copy()
        self.matrix_cost = self.matrix_cost.copy()
        self.aux_o2 = np.zeros(len(NAMES))
        self.aux_o2[J["whole_O2"]] = 1.0
        self.nadph[J["whole_NADPH"]] = -1.0
        self.nadh[J["whole_NADH"]] = -1.0
        self.cyt_cost[J["whole_ATP"]] = 1.0
        self.matrix_cost[J["whole_ATP_m"]] = 1.0
        self.charge = self.cyt_cost + self.matrix_cost
        for i, a in enumerate(AA):
            self.nonprotein[i, J["whole_aa_" + a]] = 1.0
        for a in BATH_PORTS:
            self.external[EXT[a], J["whole_bath_" + a]] = 1.0
        self.ribose_carbon = 6 * self.hexose + 3 * self.gap
        for name, row in zip(
            CARBON,
            (self.g6p, self.f6p, self.dhap, self.gap, self.pg3, self.pyruvate),
            strict=True,
        ):
            row[J["whole_" + name]] = 1.0
        self.hexose = self.g6p + self.f6p
        self.triose = self.dhap + self.gap
        self.upstream = 2 * self.hexose + self.triose + self.pg3

    def row(self, name):
        return self.net[self.keys.index(name)]

    def bounded_rates(self, dry_pg=DRY_PG):
        return fmol_h(self.lower, dry_pg), fmol_h(self.upper, dry_pg)

    def net_of(self, name):
        return {key: float(v) for key, v in zip(self.keys, self.net[:, J[name]], strict=True) if v}

    def signed_reactions(self, flux):
        return {k: float(v) for k, v in zip(self.id, self.paths @ flux, strict=True) if v}


@lru_cache(maxsize=1)
def network():
    return Network(json.loads((DATA / "network.json").read_text()))
