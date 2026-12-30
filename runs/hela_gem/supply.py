"""Interval stoichiometric routing and a side-effect-free instantaneous allocation.

The optimizer selects path shares at accepted times. Between them we follow
the current ribosome request, not an extrapolated cell count or an LP replay.
Nonnegative capacities are enforced again on every rate call before charging
the host. A rate in this file is fmol / living cell / hour unless labeled.
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

from .charging import Charging
from .exchange import ASCT2
from .genome import Genome, Quota, albumin_rates
from .material import (
    BIRTH,
    DIGEST,
    ENDOCYTOSIS,
    EXCHANGE,
    FEEDS,
    JOBS,
    MESSAGE,
    NX,
    PROTEIN,
    RENEWAL,
    REPAIR,
    SUPPLY,
    Boundary,
    Policy,
    Production,
)
from .network import (
    BATH,
    CDP_CHO,
    CHO,
    CTP,
    EXT,
    GSH,
    GTP,
    NA,
    NAMES,
    PC,
    PCHO,
    REUSE,
    RNA_STORE,
    STORES,
    TASKS,
    TRANSFERS,
    J,
    network,
)
from .routes import COUNTERS, FACILITATED
from .units import AA, INDEX, E, H, Q
from .units import MOLECULES_PER_FMOL as F

ASP, GLY, SER, ASN = (INDEX[k] for k in "DGSN")
# Timescales are assumed smooth accessibility limits, not solver time
# steps. They force a vanishing outward rate at each empty pool.
CARBON_H = 1 / 60
ENERGY_H = 1 / 30
# Shorter than amino-acid storage. A dNTP pool can support replication
# for only minutes. This is a replaceable kinetic access scale.
STORE_H = 1 / 60
LIMITED = (*AA, *STORES, "NADPH")
# Generic AA carrier half-saturations in mM. See transport_data/README:
# LAT1 64.5 and 111.6 uM in two borrowed human assays, system A 0.22 mM
# for an analogue in starved HeLa. Other classes are estimates.
HALF = dict(LAT=0.10, LAT3=0.15, SNAT=0.22, EAAT=0.10, CAT=0.10, xCT=0.05)


@dataclass(frozen=True)
class Constraints:
    B: np.ndarray  # signed paths per client unit (positive extents)
    cost: np.ndarray  # nonnegative usage of constrained capacities
    limit: np.ndarray
    change: np.ndarray  # change of the free AA pools per client unit
    base: np.ndarray  # host net sources, including recovered chains
    priority: np.ndarray  # routing objective, not a biological likelihood
    production: Production
    store_change: np.ndarray
    maximum: np.ndarray
    names: tuple


@dataclass(frozen=True)
class Plan:
    shares: np.ndarray  # product fractions, summed within amino acid
    forecast: np.ndarray  # interval-start feasibility diagnostic
    paths: np.ndarray
    ranges: dict
    genome: Quota | None = None


@dataclass(frozen=True)
class Result:
    paths: np.ndarray
    exchange: np.ndarray
    made: np.ndarray
    pool_change: np.ndarray  # before dilution
    stock_change: np.ndarray
    polymerized: np.ndarray
    scale: float
    transcription: float
    growth: float
    renewal: float
    repair: float
    exchange_factor: float
    capture_factor: float
    digest_factor: float
    limiting: tuple[str, ...]
    requested_limits: tuple[str, ...]
    min_margin: float
    spare_lat: float
    fuel_draw: float
    fixed_atp: float
    diverted_nadh: float
    foregone_atp: float
    # Q/E accounting terms are folded into the existing host derivative.
    gln_in: float
    amide: float
    glutamate_other: float
    genome: Quota | None = None


def solve(c, a, b, bounds):
    # SciPy forwards threads=1 to HiGHS but labels it an unrecognized
    # SciPy option. All other warnings and LP failures remain visible.
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Unrecognized options detected: .*threads.*",
            category=OptimizeWarning,
        )
        r = linprog(
            c,
            A_ub=a,
            b_ub=b,
            bounds=bounds,
            method="highs",
            options={"threads": 1, "primal_feasibility_tolerance": 1e-8},
        )
    if not r.success:
        raise RuntimeError(f"Human-GEM routing: {r.message}")
    return np.maximum(0.0, r.x)


def birth_fraction(req, p):
    # A protein deficit shrinks the average viable cell. It cannot
    # produce negative births or free DNA and lipid for the medium.
    net = req.new_pg_h - req.loss_pg_h
    return max(0.0, (req.new_pg_h * p - req.loss_pg_h) / net) if net > 0 else 0.0


def accessible(stock):
    """Capacity to mobilize stored solute, fmol/cell, not a stock reset.

    A 0.001 fmol half-saturation (~0.5 µM in 2 pL) is an assumed
    near-zero regularization of the storage release rate. It keeps a
    dwindling pool positive without inventing solute or limiting direct
    use of newly arrived or recycled residues.
    """
    return stock * (stock / (stock + 0.001))


def pressure(usage, limit):
    ratio = np.ones_like(limit)
    np.divide(limit, usage, out=ratio, where=usage > limit)
    return ratio


def constrain(x, cost, limit):
    """Apply the tightest participating constraint to each rate together."""
    ratios = pressure(cost @ x, limit)
    bottleneck = np.flatnonzero(ratios < 1)
    if len(bottleneck):
        # Track the strictest fraction, never multiply for coincident gates.
        factors = np.ones_like(x)
        for k in bottleneck:
            np.minimum(factors, ratios[k], where=cost[k] > 0, out=factors)
        x *= factors
    return bottleneck


PRIORITY = (REPAIR, RENEWAL, MESSAGE, ENDOCYTOSIS, DIGEST, PROTEIN, BIRTH, EXCHANGE)


def direct_services(x, cost, limit):
    """Prioritize maintenance and transcription on dedicated resources.

    A common RPIA or choline bottleneck can otherwise suppress its own
    maintenance while requesting expansion which will never be realized.
    Other constraints, including shared amino-acid supplies and energy,
    remain joint bounds on all consumers.
    """
    tight = np.flatnonzero(cost @ x > limit)
    tight = tight[~np.any(cost[tight, :NA], axis=1)]
    if len(tight):
        left = limit[tight].copy()
        for k in PRIORITY:
            use = cost[tight, k]
            need = use > 0
            if np.any(need):
                x[k] = min(x[k], np.min(left[need] / use[need]))
                left = np.maximum(0.0, left - x[k] * use)
        # The non-buffered adenine incorporated here has been charged.
        # Let soluble precursor producers compete for the remainder.
        # Re-scaling all clients a second time would empty neither the
        # available stocks nor the capacity, and suppress useful synthesis.
        constrain(x[SUPPLY], cost[tight, SUPPLY], left)
    return tight


class Supply:
    def __init__(self, enzymes, policy=Policy()):
        self.enzyme = e = enzymes
        self.policy = policy
        self.genome = Genome(e, policy) if policy.genome else None
        # The host's fast Gln and Glu exchange and GLS can drain more
        # than a full pool per 15 min after Gln withdrawal. Do not count
        # that transient drain as an instantaneous absence of substrate.
        # Give just the two pre-existing aqueous pools 3 min access.
        self.release_h = np.full(len(AA), policy.buffer_h)
        self.release_h[[Q, E]] = min(0.05, policy.buffer_h)
        self.net = n = network()
        self.gross_paths = np.abs(n.paths)
        self.asct = ASCT2(n)
        self.charging = Charging(e, policy)
        self.carrier_columns, self.carriers, self.km = [], [], []
        self.substrate = []
        self.lat, self.donors = [], []
        for j, name in enumerate(NAMES[:NA]):
            family, a = name.split("_")
            if family == "LAT" or family[3:] in COUNTERS and family.startswith("LAT"):
                self.lat.append(len(self.carrier_columns))
                self.donors.append(Q if family == "LAT" else INDEX[family[3:]])
                family = "LAT"
            if family in HALF:
                self.carrier_columns.append(j)
                self.carriers.append(e.i[{"LAT": "LAT1"}.get(family, family)])
                self.km.append(HALF[family])
                self.substrate.append(EXT["CySS" if family == "xCT" else a])
        self.carrier_columns = np.array(self.carrier_columns)
        self.carriers = np.array(self.carriers)
        self.substrate = np.array(self.substrate)
        self.km = np.array(self.km)
        self.lat = np.asarray(self.lat, dtype=int)
        self.donors = np.asarray(self.donors, dtype=int)
        self.alt = self.carrier_columns[self.lat[self.donors != Q]]
        self.alt_donors = self.donors[self.donors != Q]
        self.lat3 = [j for j in range(NA) if NAMES[j].startswith("LAT3_")]
        self.lat_pairs = np.array([[J["LAT_" + k], J["LAT3_" + k]] for k in FACILITATED])
        self.by_product = {a: np.flatnonzero(n.product == k) for k, a in enumerate(AA)}
        self.by_product = {a: cols for a, cols in self.by_product.items() if len(cols)}
        self.snat2 = np.zeros(len(NAMES))
        self.snat2[[J["SNAT_H"], J["SNAT_F"]]] = 1.0
        self.dhodh = n.row("ubiquinol[m]").copy()
        self.respiratory = self.dhodh + n.extra_nadh + 2 * n.aux_o2
        # Each five electron pairs from PDH + citrate shuttling displace
        # one host pyruvate oxidation. Reuse the released enzyme slots
        # only on this same route. Leave small DHODH savings unassigned.
        self.site_debit = e.usage.copy()
        self.shared_oxidation = [e.i[k] for k in ("MPC", "PDC", "CS", "MDH2")]
        self.site_debit[self.shared_oxidation] -= 0.2 * n.extra_nadh
        if np.any(self.site_debit < 0):
            raise ValueError("Net activity credit exceeds use")
        self.charge = n.charge.copy()
        self.charge[J["SNAT_Q"] :] = 0
        self.price = np.zeros(NX)
        self.price[SUPPLY] = 0.02
        # Alternative priorities among equal requests. Favor inexpensive
        # entry/processing or preserve glutamine for amide and fuel use.
        # A small strictly positive path toll excludes gratuitous cycles.
        self.price[:NA] = (
            np.abs(n.paths[:, :NA]).sum(axis=0)
            + 0.5 * self.charge[:NA]
            + 0.05 * np.maximum(0.0, -n.aa[E, :NA])
        )
        # In a tie, prefer the supported Gln pair to weaker alternatives.
        self.price[self.alt] += 0.25
        if policy.selection == "spare_gln":
            self.price[:NA] += 4 * np.maximum(0.0, -n.aa[Q, :NA])
        # Entry can use only actual BATH, not gross import + simultaneous
        # re-export. Glu can be exported in exchange for cystine.
        self.imports = np.maximum(n.external, 0.0)
        self.carbon = np.stack(
            [
                n.g6p,
                n.f6p,
                n.dhap,
                n.gap,
                n.pg3,
                n.pyruvate,
                np.maximum(-n.nadh, 0.0),
                np.maximum(n.nadh, 0.0),
                self.respiratory,
                n.shuttle_use,
            ]
        )
        self.names = (
            *e.names,
            "SNAT2 only",
            *("bath " + a for a in BATH),
            "G6P",
            "F6P",
            "DHAP",
            "GAP",
            "3PG",
            "pyruvate",
            "NADH",
            "NAD+",
            "respiratory pairs",
            "matrix NADH",
            "bath Q",
            "ATP",
            "matrix ATP",
            "GTP cycling",
            *("entry " + NAMES[j] for j in self.carrier_columns),
        )
        self.energy_row = self.names.index("ATP")
        self.gtp_cost = np.zeros(NX)
        self.gtp_cost[PROTEIN] = 2.0
        # The two measured choline kinases share a bulk expression
        # cohort in this host. Compute each one's unsaturated fraction.
        ck = e.groups[e.i["CHKA/CHKB"]]
        rates = np.array(ck.copies) * ck.turnover_s
        self.alpha_fraction = rates[ck.genes.index("CHKA")] / rates.sum()
        self.takes = np.eye(NX)[self.carrier_columns]
        # Finite intrinsic source bounds and signed reaction capacities
        # apply in addition to each much smaller expression-derived bound.
        low, high = n.bounded_rates(policy.dry_pg)
        # A reaction used in both directions (e.g. CDP kinase) has
        # symmetric native bounds here. Limit gross directional throughput
        # by the smaller magnitude. The same machinery is shared across jobs.
        native = np.min(
            np.where(n.paths < 0, -low[:, None], np.where(n.paths > 0, high[:, None], np.inf)),
            axis=1,
        )
        self.group_bound = np.array(
            [min(native[n.id.index(rid)] for rid in g.reactions) for g in e.groups]
        )
        self.native = native
        self.activity = np.ones(len(e.groups))
        for i, g in enumerate(e.groups):
            if g.family in ("LAT1", "xCT", "LAT3", "CAT", "SNAT", "EAAT"):
                self.activity[i] = policy.carrier_activity
        self.activity[e.i["LAT1"]] *= policy.lat_activity
        self.activity[e.i["SLC1A5"]] *= policy.carrier_activity * policy.asct_activity
        # Single, named points of intervention on the actual sites.
        # RPIA uses one turnover per oxidative ribose, two per three
        # nonoxidative riboses. Both transketolase steps share TKT.
        self.activity[e.i["RPIA"]] *= policy.nucleotide_activity
        self.activity[e.i["TKT"]] *= policy.tkt_activity
        self.activity[e.i["CHKA/CHKB"]] *= policy.membrane_activity
        self.activity[self.charging.sites] *= policy.synthetase_activity
        self.activity[e.i["LARS1"]] *= policy.lars_activity
        self.activity[e.i["NNT"]] *= policy.nnt_activity
        self.activity[e.i["FASN"]] *= policy.fasn_activity
        self.activity[e.i["GCL"]] *= policy.gcl_activity
        self.activity[e.i["GLUL"]] *= policy.glul_activity
        self.readouts = {k: n.paths[n.id.index(k)] for k in ("MAR05493", "MAR05085", "MAR05324")}
        self.readouts["Gln_for_exchange"] = -n.q_in.copy()
        self.readouts["Gln_for_exchange"][NA:] = 0.0
        self.q_import = np.maximum(n.q_in, 0.0)

    def ribose(self, d, b, maximum, caps):
        """Choose a feasible upstream mix before budgeting downstream jobs.

        The split refers to current de novo requests only. Each realized
        PRPS turnover consumes exactly one R5P, even after an RNA, DNA
        or growth request is reduced. NMP reuse bypasses both branches.
        """
        n, e = self.net, self.enzyme
        # Apparent F6P affinity from a ferricyanide half-reaction
        # (human transketolase, PMID 22082276). Transfer as an effective
        # donor term. The 0.1 mM GAP scale is assumed. Apply this ceiling
        # once for a shared enzyme turning over with two substrate pairs.
        tkt = e.i["TKT"]
        caps[tkt] *= d.f6p / (0.34 * d.whole_pl + d.f6p) * d.gap / (0.10 * d.whole_pl + d.gap)
        ribose = n.prps @ b
        demand = ribose[: SUPPLY.start].sum() + ribose[SUPPLY] @ maximum
        capacity = 3 * min(
            caps[tkt] / 2,
            caps[e.i["RPE"]] / 2,
            caps[e.i["TALDO1"]],
            d.f6p / (2 * CARBON_H),
            d.gap / CARBON_H,
        )
        # Relegate unmet rearrangement to oxidation. That assignment
        # still faces G6PD, PGD, RPIA, G6P and all other common limits.
        share = min(self.policy.nonoxidative_share, capacity / demand) if demand > 0 else 0.0
        b[J["nonox_R5"]] = (share / 3) * ribose
        b[J["ox_R5"]] = (1 - share) * ribose

    def constraints(self, d: Boundary, genome=None):
        p, n, e, req = self.policy, self.net, self.enzyme, d.request
        gsh_exit = max(0.0, d.stocks[GSH]) * p.gsh_efflux_h
        process, maximum = req.conversion(d.stocks, d.stock_target, p.restore_h, gsh_exit)
        b = process.paths
        if genome is not None:
            # The full LP routes a *unit*. Only actual protein, PC and
            # births purchase those units. Shared budgets apply below.
            b[TASKS[0], PROTEIN] = req.cyt_aa.sum()
            b[TASKS[1], BIRTH] = req.membrane
            b[TASKS[1], REPAIR] = req.repair
            b[TASKS[2], BIRTH] = req.growth
            b[TASKS[3], ENDOCYTOSIS], b[TASKS[4], DIGEST] = albumin_rates(d, p)
            b[TRANSFERS] = genome.transfer @ b[TASKS]
        # Supply two acyl chains per PC, even for repair. Renewal can
        # import both, expansion requires the selected local fraction.
        # A thinning extracellular FA bath forces additional synthesis.
        # Couple both routes to the *realized* PC extents. No free pools
        # of malonyl-CoA, citrate or intracellular fatty acid are created.
        required = 2 * b[PC]
        buy = required.copy()
        buy[BIRTH] *= 1 - p.lipogenesis
        available = d.medium_mm[EXT["FA"]] * 1.0e9 * d.volume_ml / (d.cells * p.buffer_h)
        if buy.sum() > available:
            buy *= available / buy.sum()
        b[J["FA_entry"]] = buy
        b[J["FASN_FA"]] = required - buy
        stores = np.maximum(d.stocks, 0.0)
        free = np.maximum(d.pools, 0.0)
        base = req.returned.copy()
        base[Q] += d.gln_transport - d.gls
        base[E] += d.gls - d.aspartate - d.deamination - d.glu_boundary
        base[ASP] += d.aspartate
        caps = np.minimum(d.capacity * self.activity, self.group_bound)
        self.ribose(d, b, maximum, caps)
        b[self.asct.columns, EXCHANGE] = self.asct.rates(d, free, caps[e.i["SLC1A5"]])
        change = n.nonprotein @ b
        change[:, PROTEIN] -= req.aa
        # Host transport and oxidation already used these sites. The
        # remaining system-A capacity is shared by other substrates.
        i = e.i["SNAT"]
        snat = caps[i]
        caps[i] = max(0.0, snat - max(0.0, d.gln_transport))
        # Existing host oxidation and malate-aspartate shuttle have
        # priority. Approximate one MDH2 use also for the OAA consumed
        # by GOT2. No extrapolated capacity increase if host demand
        # already exceeds a transferred maximum.
        caps[self.shared_oxidation] -= d.pyruvate_oxidized
        caps[e.i["MDH1"]] -= d.shuttle_nadh
        caps[e.i["MDH2"]] -= d.shuttle_nadh + d.aspartate
        np.maximum(caps, 0.0, out=caps)
        caps[e.i["AK1"]] = max(0.0, caps[e.i["AK1"]] - abs(d.adenylate_kinase))
        # Human choline kinase Km values in mM, divided stoichiometric
        # capacity from CHKA (alpha2 or alpha1) and CHKB (unmodified or
        # PKA-treated). See kinetic_data. Whole-cell concentrations proxy
        # the soluble cytosolic pools. CTL, PCYT1A, CEPT1 and CHPT1 have
        # assumed accessibility scales and no extra synthesis or loss.
        cho = stores[CHO] / d.whole_pl
        atp = d.cyt_atp / d.whole_pl
        ka, kt = (1.69, 0.35) if p.kinetics == "assay_low" else (0.098, 0.41)
        kb, kb_atp = (0.42, 0.65) if p.kinetics == "assay_high" else (0.62, 0.8751)
        alpha = cho / (ka + cho) * atp / (kt + atp)
        beta = cho / (kb + cho) * atp / (kb_atp + atp)
        caps[e.i["CHKA/CHKB"]] *= self.alpha_fraction * alpha + (1 - self.alpha_fraction) * beta
        external_cho = d.medium_mm[EXT["Cho"]]
        caps[e.i["CTL"]] *= external_cho / (0.02 + external_cho)
        caps[e.i["PCYT1A/PCYT1B"]] *= (
            stores[PCHO] / (0.05 + stores[PCHO]) * stores[CTP] / (0.1 + stores[CTP])
        )
        caps[e.i["CEPT1/CHPT1"]] *= stores[CDP_CHO] / (0.005 + stores[CDP_CHO])
        # GCL holoenzyme apparent substrate affinities in mM. Use net
        # export and dilution to request replacement, capped *before*
        # allocating uptake. GSS borrows glycine/ATP affinities from
        # the GAB analogue assay. Omit separate gamma-Glu-Cys storage.
        cys = free[INDEX["C"]] / d.whole_pl
        gly = free[GLY] / d.whole_pl
        glu = free[E] / d.amino_pl
        # GLUL transfers one nitrogen already released by GLS or GLUD.
        # Use 3 mM Glu and 2 mM ATP (human radiometric assay,
        # PMC1218900). Limit access to the current host ammonia flux.
        # No extracellular reuptake. Saturation by that local nitrogen
        # supply is optimistic because its concentration is unresolved.
        gs = e.i["GLUL"]
        caps[gs] = min(d.gls + d.deamination, caps[gs] * glu / (3.0 + glu) * atp / (2.0 + atp))
        caps[e.i["GCL"]] *= glu / (0.46 + glu) * cys / (0.07 + cys) * atp / (0.44 + atp)
        caps[e.i["GSS"]] *= gly / (0.58 + gly) * atp / (0.025 + atp)
        maximum[GSH] = min(maximum[GSH], caps[e.i["GCL"]], caps[e.i["GSS"]])
        # Restrict enzyme flow when its intracellular substrate disappears.
        # These fmol scales approximate near-saturation, not measured Km.
        caps[e.i["xCT"]] *= free[E] / (1.0 + free[E])
        caps[e.i["GPT2"]] *= free[E] / (1.0 + free[E])
        caps[e.i["ALDH18A1"]] *= free[E] / (1.0 + free[E])
        # Product of apparent saturations is an approximation to the
        # multisubstrate law. Concentrations are in mM. Gln uses the host
        # aqueous volume, Asp and G6P the available whole-cell proxy.
        # Measured Kms in kinetic_data/enzyme_measurements.csv.
        caps[e.i["ASNS"]] *= (
            free[Q] / (0.9 * d.amino_pl + free[Q]) * free[ASP] / (0.25 * d.whole_pl + free[ASP])
        )
        caps[e.i["G6PD"]] *= d.g6p / (0.03849 * d.whole_pl + d.g6p)
        caps[e.i["SHMT1"]] *= free[SER] / (0.1 + free[SER])
        # A common capacity also answers the narrower SNAT2-only rules.
        snat2 = caps[i] * d.snat2 / d.active[i] if d.active[i] > 0 else 0.0
        c = d.medium_mm[self.substrate]
        sat = c / (c + self.km)
        # One carrier turnover needs both internal and external substrates.
        # Preserve the original 1 fmol Gln scale. Use an assumed weaker
        # 3 mM intracellular half-saturation for the exploratory alternatives.
        donor = free[self.donors]
        half = np.where(self.donors == Q, 1.0, 3.0 * d.whole_pl)
        access = donor / (donor + half)
        if not p.additional_donors:
            access[self.donors != Q] = 0.0
        sat[self.lat] *= access
        # Passive facilitated routes cannot import uphill. The low-glucose
        # HPLC values represent the entire rapidly accessible amount.
        for j in self.lat3:
            k = np.searchsorted(self.carrier_columns, j)
            inside = free[n.product[j]] / d.whole_pl
            sat[k] = max(0.0, c[k] - inside) / (self.km[k] + c[k] + inside)
        self.charging.limit(caps, free, d)
        enzyme_cost = self.site_debit @ b
        if genome is not None:
            enzyme_cost += genome.shared @ b[TASKS]
        # Two elongation GTP turnovers per residue, regenerated through
        # NME at the expense of the two ALREADY charged host ATP-to-ADP
        # equivalents. No extra energy debit or GTP sink. An assumed
        # 1/s recycling limit empties this channel at zero GTP.
        cycling = self.gtp_cost * req.aa.sum()
        enzyme_cost[e.i["NME"]] += cycling
        enzyme_cost[self.carriers, self.carrier_columns] /= np.maximum(1e-5, sat)
        # Apply the narrow SNAT2 bound as well as the common SNAT row.
        cost2 = self.snat2[:NA] * enzyme_cost[i, :NA]
        snat_row = np.zeros(NX)
        snat_row[:NA] = cost2
        entry = caps[self.carriers] * sat
        # A small fraction of the fast glycolytic pools is accessible per
        # second. NAD(H) cycles much faster than amino acid storage. The
        # apparent 10/s scale gives zero draw at either empty redox pool.
        carbon = np.array(
            [
                d.g6p / CARBON_H,
                d.f6p / CARBON_H,
                d.dhap / CARBON_H,
                d.gap / CARBON_H,
                d.pg3 / CARBON_H,
                d.pyruvate / CARBON_H,
                36000 * d.nadh,
                36000 * d.nad,
                5 * d.pyruvate_oxidized,
                d.shuttle_nadh,
            ]
        )
        # A quinol or NADH requires 0.5 O2 to reoxidize. Reassign from the
        # 2.5 O2/pyruvate share, without changing total respiratory credit.
        # The host would otherwise oxidize this same reducing power.
        # Constrain gross demand by the consequent *decrease* in available
        # ATP. Only the adapter books this decrease in ATP production.
        charge = (self.charge + d.atp_per_o2 * (0.5 * n.shuttle_use + n.aux_o2)) @ b
        charge[PROTEIN] += 4 * req.aa.sum()
        budget = max(
            0.0,
            d.atp_made + d.cyt_atp / ENERGY_H - d.basal_cyt - d.basal_matrix - req.retirement_cost,
        )
        # Charge proline production to the matrix explicitly.
        cost = np.vstack(
            (
                enzyme_cost,
                snat_row,
                np.maximum(0.0, self.imports @ b),
                self.carbon @ b,
                self.q_import @ b,
                charge,
                n.matrix_cost @ b,
                cycling,
                self.takes,
            )
        )
        medium = d.medium_mm * (d.volume_ml * 1e9 / d.cells)  # mM*mL -> fmol
        # The host's pre-existing SNAT uptake has first claim on the
        # available medium Gln. Never use simultaneous export as a source.
        remaining_q = max(
            0.0,
            d.gln_mm * d.volume_ml * 1.0e9 / (d.cells * p.buffer_h) - max(0.0, d.gln_transport),
        )
        cap = np.concatenate(
            (
                caps,
                [snat2],
                medium / p.buffer_h,
                carbon,
                [remaining_q],
                [budget, d.matrix_atp / ENERGY_H, 3600 * stores[GTP]],
                entry,
            )
        )
        names = self.names
        if genome is not None:
            blocked = TASKS[genome.feasible == 0.0]
            cost = np.vstack((cost, genome.extra @ b[TASKS], b[J["whole_lysosome_H"]], b[blocked]))
            cap = np.r_[
                cap, genome.limits(d), p.lysosomal_protons_s * H / F, np.zeros(len(blocked))
            ]
            names = (
                *names,
                *genome.names,
                "lysosome H+ exit",
                *("infeasible " + NAMES[k] for k in blocked),
            )
        return Constraints(
            b,
            cost,
            cap,
            change,
            base,
            self.price,
            process,
            n.stores @ b - process.use,
            maximum,
            names,
        )

    def plan(self, d: Boundary, *, ranges=False):
        """Select routing for one interval. Fix maintenance and transcription
        before searching for the largest compatible translation request.
        Prefer preserving growth if the maximum is degenerate.
        """
        lin = self.constraints(d)
        genome = self.genome.solve(d, lin) if self.genome is not None else None
        if genome is not None:
            lin = self.constraints(d, genome)
        n = self.net
        stock = np.maximum(0.0, d.pools)
        # Frozen rates are an instantaneous estimate only, a poor predictor
        # of changing intracellular Gln when withdrawal begins.
        available = np.maximum(0.0, lin.base + accessible(stock) / d.interval_h)
        a = np.vstack((lin.cost, -lin.change, -lin.store_change, -n.nadph @ lin.B))
        b = np.concatenate(
            (
                lin.limit,
                available,
                accessible(np.maximum(0.0, d.stocks)) / d.interval_h,
                [0.0],
            )
        )
        bounds = [(0.0, None)] * NA + [(0.0, 1.0)] * (JOBS.stop - NA)
        bounds += [(0.0, v) for v in lin.maximum]
        # Lexicographic optima. No implicit biomass sink or growth target.
        # Fractional jobs remain possible under complete withdrawal.
        # Do not let expansion subsidize a prior service with its
        # coproducts before net protein production is positive.
        bounds[BIRTH] = (0.0, 0.0)
        goal = np.zeros(NX)
        best = np.zeros(NX)
        for k in PRIORITY:
            if k == BIRTH:
                bounds[k] = (0.0, min(1.0, birth_fraction(d.request, best[PROTEIN])))
            goal[k] = -1.0
            best = solve(goal, a, b, bounds)
            goal[k] = 0.0
            value = min(bounds[k][1], best[k])
            bounds[k] = (max(0.0, value - 1e-8), value)
        # Prefer maintaining inventories to borrowing from the initial pool.
        # Slacks permit a depleting bath. Once refill and clients are fixed,
        # minimize the stated routing objective.
        refill = np.r_[
            lin.base + (stock - d.target) / self.policy.restore_h,
            -lin.production.restoration,
        ]
        deficit = -np.vstack((lin.change, lin.store_change))
        deficit[:, BIRTH] += d.request.growth * np.r_[stock, d.stock_target]
        expanded = np.block([[a, np.zeros((len(a), len(refill)))], [deficit, -np.eye(len(refill))]])
        rhs = np.r_[b, refill]
        prices = np.full(len(refill), 12.0)
        # The large, fast host Q/E pools already have feedback. Never
        # displace useful production merely to avoid an initial Q/E change.
        prices[[Q, E]] = 0.01
        plan = solve(
            np.r_[lin.priority, prices],
            expanded,
            rhs,
            bounds + [(0.0, None)] * len(refill),
        )[:NX]
        shares = np.zeros(NA)
        for aa, cols in self.by_product.items():
            made = plan[cols] * n.yield_aa[cols]
            if made.sum() > 1e-7:
                shares[cols] = made / made.sum()
            else:
                # No demand at this point. Choose a feasible low-cost
                # route for a later intra-interval request, still capped.
                ok = [j for j in cols if np.all(lin.limit[lin.cost[:, j] > 0] > 0)]
                if ok:
                    shares[min(ok, key=lambda j: lin.priority[j])] = 1.0
        fva = self.variability(lin, a, b, plan) if ranges else {}
        return Plan(shares, plan[JOBS], lin.B @ plan, fva, genome)

    def variability(self, lin, a, b, x):
        """Ranges at fixed service and gross AA arrivals. No stock cycling."""
        bounds = [(0.0, None)] * NA + [(v, v) for v in x[NA:]]
        gross = np.zeros((len(self.by_product), NX))
        for i, cols in enumerate(self.by_product.values()):
            gross[i, cols] = self.net.yield_aa[cols]
        a = np.vstack((a, gross, -gross))
        # Tolerate rounding at tight corners of an otherwise feasible face.
        totals = gross @ x
        b = np.r_[b + 1.0e-9, totals + 1.0e-7, -totals + 1.0e-7]
        fva = {}
        for name, row in self.readouts.items():
            obj = row @ lin.B
            fva[name] = [float(obj @ solve(sign * obj, a, b, bounds)) for sign in (1, -1)]
        return fva

    def draws(self, d, lin):
        """Direct production, consumption and mobilizable stocks per hour."""
        change = np.vstack((lin.change, lin.store_change, self.net.nadph @ lin.B))
        initial = np.r_[
            np.maximum(0.0, lin.base + accessible(np.maximum(0.0, d.pools)) / self.release_h),
            accessible(np.maximum(0.0, d.stocks)) / STORE_H,
            0.0,
        ]
        return np.maximum(change, 0.0), np.maximum(-change, 0.0), initial

    def live_ranges(self, d, r):
        """Keep the actual job rates, admissible draws and gross production.

        This is a separate conditional range from freezing all host inputs
        for the whole planning horizon. It contains the actual point.
        """
        lin = self.constraints(d, r.genome)
        sources, sinks, initial = self.draws(d, lin)
        a = np.vstack((lin.cost, sinks - sources))
        b = np.concatenate((lin.limit, initial))
        return self.variability(lin, a, b, self.decision(d, r))

    @staticmethod
    def decision(d, r):
        """Recover the constrained variables from the actual decision."""
        growth = r.growth / d.request.growth if d.request.growth else 0.0
        outputs = r.paths[FEEDS]
        outputs[RNA_STORE] += r.paths[REUSE][1:]
        return np.r_[
            r.paths[:NA],
            r.scale,
            r.transcription,
            growth,
            r.renewal,
            r.repair,
            r.exchange_factor,
            r.capture_factor,
            r.digest_factor,
            outputs,
        ]

    def allocate(self, d: Boundary, plan: Plan):
        """Continuous material balance on the selected routes, without LP side effects."""
        n, p, req = self.net, self.policy, d.request
        lin = self.constraints(d, plan.genome)
        x = np.ones(NX)
        x[SUPPLY] = lin.maximum
        # Net formation and restocking use the current living cell. A
        # translation decline can transiently leave previously requested
        # material in the free pools, never in a fictitious protein sink.
        desired = (
            -lin.change[:, NA:] @ x[NA:]
            - lin.base
            + (d.target - d.pools) / p.restore_h
            + req.growth * d.pools
        )
        if p.additional_donors:
            # Counter-substrates are withdrawn from their own dynamic
            # pools, never generated by the carrier. Replenishing those
            # pools costs real synthesis or transport on a different route.
            incoming = np.maximum(0.0, desired[n.product[self.alt]]) * plan.shares[self.alt]
            desired += np.bincount(self.alt_donors, incoming, minlength=len(AA))
        for source, dest, name in ((SER, GLY, "SHMT_G"), (ASP, ASN, "ASNS_N")):
            desired[source] += max(0.0, desired[dest]) * plan.shares[J[name]]
        x[:NA] = np.maximum(0.0, desired[n.product]) * plan.shares / n.yield_aa
        # Counterexchange and Asn synthesis can increase the demand for
        # local Gln. Constrain the resulting extra synthesis below.
        wanted_q = desired[Q] - n.nonprotein[Q, :NA] @ x[:NA] + x[J["GLUL_Q"]]
        x[J["GLUL_Q"]] = max(0.0, wanted_q) * plan.shares[J["GLUL_Q"]]
        # First meet the material constraints. Charging a pre-shortage
        # translation request would incorrectly crowd out transcription.
        staged = lin.limit.copy()
        staged[self.energy_row] = np.inf
        planned = x[self.lat_pairs]
        limits = set(direct_services(x, lin.cost, staged))
        limits.update(constrain(x, lin.cost, staged))
        # Simultaneous source/consumer scaling. An interrupted donor route
        # also constrains downstream consumers. Recompute after every cut.
        # Include cytosolic NADPH produced in the oxidative PPP, with no
        # invisible reduced cofactor import. Excess goes to an open boundary.
        sources, sinks, initial = self.draws(d, lin)
        # Refeeding can restore LARS activity within minutes. At the
        # depleted boundary an almost zero V requirement may fit LAT3
        # alone. Once demand picks up, do not freeze the other carrier
        # out of use for the rest of the interval. Offer only unmet
        # one-for-one imports to the alternate transporter. No extra
        # capacity or material is created. Capacity, downhill gradient,
        # co-substrate, uptake and pool constraints apply before use.
        if p.parallel_carriers and np.any(planned > x[self.lat_pairs]):
            remainder = np.zeros_like(x)
            remainder[self.lat_pairs] = (planned - x[self.lat_pairs])[:, ::-1]
            available = np.maximum(0.0, staged - lin.cost @ x)
            constrain(remainder, lin.cost, available)
            gln = max(0.0, initial[Q] + (sources[Q] - sinks[Q]) @ x)
            counter = sinks[Q] @ remainder
            if counter > gln:
                remainder[self.lat_pairs[:, 0]] *= gln / counter
            x += remainder
        bound = set()
        # When Q is limiting, less Asn synthesis also means less Glu
        # returned. The two deductions can alternate for many iterations.
        # Keep small extents on the same absolute tolerance as restocking
        # (1e-9 fmol per hour is <0.001 molecule per hour).
        for _ in range(256):
            x[BIRTH] = min(x[BIRTH], birth_fraction(req, x[PROTEIN]))
            # Reduce upstream inventory requests if the actual consumers
            # were limited. Soluble pools can still recover toward target.
            np.minimum(x[SUPPLY], lin.production.needs(x), out=x[SUPPLY])
            avail = initial + sources @ x
            take = sinks @ x
            if np.max(take - avail) > 1.0e-9:
                bound.update(constrain(x, sinks, avail))
                continue
            # Reconcile actual synthesis and catalytic use. Return unsent
            # imports to the carrier budget and medium. The remaining
            # excess/deficit replenishes/depletes the real free pool.
            supplied = np.bincount(n.product, x[:NA] * n.yield_aa, minlength=len(AA))
            need = (
                supplied
                - lin.change @ x
                - lin.base
                + (d.target - d.pools) / p.restore_h
                + req.growth * x[BIRTH] * d.pools
            )
            excess = supplied - np.maximum(0.0, need)
            if np.max(excess) > 1.0e-9:
                x[:NA] *= pressure(supplied, np.maximum(0.0, need))[n.product]
                continue
            charge = lin.cost[self.energy_row]
            if charge @ x > lin.limit[self.energy_row] + 1.0e-10:
                constrain(x, charge[None, :], lin.limit[[self.energy_row]])
                limits.add(self.energy_row)
                continue
            break
        else:
            raise ArithmeticError("Coupled donor and consumer rates did not converge")
        flux = lin.B @ x
        actual = req.aa * x[PROTEIN]
        delta = lin.base + lin.change @ x
        # Cytosolic Asp receives the oxygen-budgeted mitochondrial product.
        # Only overflow is exported. MAR09737 has no annotated transporter,
        # so assume a 0.5 h clearance of excess. Do not sell dilution as exit.
        overflow = max(0.0, d.pools[ASP] - d.target[ASP]) / p.restore_h
        overflow = min(overflow, max(0.0, delta[ASP] + d.pools[ASP] / p.buffer_h))
        flux[J["GSH_exit"]] = p.gsh_efflux_h * max(0.0, d.stocks[GSH])
        flux[J["Asp_exit"]] = overflow
        delta[ASP] -= overflow
        q_in = d.gln_transport + n.q_in @ flux
        # This signed term is *net* of glutamine synthetase. The added
        # ATP debit is in the path cost. The host still owns both pools.
        # Carbon skeleton from amide transfer returns as glutamate. LAT
        # counterflow is a medium exchange and never an amide transfer.
        amide = (n.q_in - n.nonprotein[Q]) @ flux
        glu_other = d.glu_boundary + amide - n.nonprotein[E] @ flux
        flux[J["SNAT_Q"]] = max(d.gln_transport, 0.0)
        flux[J["Q_efflux"]] = max(-d.gln_transport, 0.0)
        flux[J["GLS"]] = d.gls
        flux[J["NH3_exit"]] = max(0.0, d.gls + d.deamination - flux[J["GLUL_Q"]])
        # Return the same signed rate used by Feed.bath, including both
        # mitochondrial ammonia release and any full-allocation exchange.
        exchange = n.external @ flux
        # Expose binding limits separately from attempted intermediate cuts.
        margin = lin.limit - lin.cost @ x
        labels = tuple(lin.names[i] for i in sorted(limits) if margin[i] < 1.0e-7) + tuple(
            "free " + LIMITED[i] for i in sorted(bound) if avail[i] - take[i] < 1.0e-7
        )
        gross = self.gross_paths @ flux
        if plan.genome is not None:
            quota = plan.genome
            joint = quota.bounded @ flux[TASKS]
            joint[: len(gross)] += gross
            if np.any(joint > quota.limits_native + 1.0e-7):
                raise ValueError("Combined gross throughput exceeds a Human-GEM bound")
        elif np.any(gross > self.native + 1.0e-7):
            raise ValueError("Host or unassigned flux exceeds a signed Human-GEM bound")
        cuts = tuple(lin.names[i] for i in sorted(limits)) + tuple(
            "free " + LIMITED[i] for i in sorted(bound)
        )
        diverted = n.shuttle_use @ flux
        polymerized = lin.production.use @ x
        return Result(
            flux,
            exchange,
            actual,
            delta,
            n.stores @ flux - polymerized,
            polymerized,
            x[PROTEIN],
            x[MESSAGE],
            req.growth * x[BIRTH],
            x[RENEWAL],
            x[REPAIR],
            x[EXCHANGE],
            x[ENDOCYTOSIS],
            x[DIGEST],
            labels,
            cuts,
            float(min(np.min(lin.limit - lin.cost @ x), np.min(avail - take))),
            float(max(0.0, margin[self.enzyme.i["LAT1"]])),
            float(self.charge @ flux),
            d.basal_cyt + d.basal_matrix,
            diverted,
            (0.5 * diverted + n.aux_o2 @ flux) * d.atp_per_o2,
            q_in,
            amide,
            glu_other,
            plan.genome,
        )
