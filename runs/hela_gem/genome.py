"""Run the complete release, preserving the HeLa model's dynamic owners.

At a communication time, find reactions for the next unit of each client
through the full, compartment-resolved network. A unit carries a signed
flux vector and its gross enzyme occupancy. During integration actual
clients and changing reserves set the extents. There is no hidden biomass
objective, free import of amino acids or independent respiratory credit.
"""

import warnings
from dataclasses import dataclass

import numpy as np
from scipy import sparse as sp
from scipy.optimize import OptimizeWarning, linprog

from .genome_input import BUFFER, CARBON, FORMULAS, LIPIDS, LOADS, PORTS, SUPPLEMENTS
from .genome_source import Sites, source
from .network import AMINO_NAMES, EXT, network
from .units import AA, H, Q
from .units import MOLECULES_PER_FMOL as F

# HeLa already accounts for the glutamine/glutamate fuel system, core
# glycolytic ATP, lactate and ATP synthase. Disable a *second* occurrence
# in this additional allocation, never delete the source columns.
ASSIGNED = (
    "MAR03802",
    "MAR03892",
    "MAR04358",
    "MAR04368",
    "MAR04373",
    "MAR04379",
    "MAR04388",
    "MAR04394",
    "MAR06916",
    "MAR05078",
    "MAR05101",
    "MAR05308",
)
PRECURSORS = (
    "glucose-6-phosphate[c]",
    "fructose-6-phosphate[c]",
    "DHAP[c]",
    "D-glyceraldehyde 3-phosphate[c]",
    "3-phospho-D-glycerate[c]",
    "pyruvate[c]",
)
P = {k: i for i, k in enumerate(PORTS)}


def albumin_rates(d, p):
    """Retained fluid pL/h times mM gives fmol/cell/h.

    Delivery is the captured fraction. Noncaptured protein stays in
    the bath. Digestion spends only the actual lysosomal inventory.
    """
    return (
        d.medium_mm[EXT["albumin"]] * p.fluid_pl_h * p.albumin_capture,
        np.log(2.0) / p.albumin_half_h * d.lysosomal_albumin,
    )


@dataclass(frozen=True)
class Quota:
    """All columns per realized unit of a client. Positive ATP means use."""

    net: np.ndarray
    gross: np.ndarray
    transfer: np.ndarray
    shared: np.ndarray
    extra: np.ndarray
    owners: tuple
    available: np.ndarray
    names: tuple
    feasible: np.ndarray
    residual: np.ndarray
    choices: tuple
    products: dict
    bounded: np.ndarray
    index: np.ndarray
    limits_native: np.ndarray

    def limits(self, d):
        return self.available * np.fromiter((d.owner_scale[k] for k in self.owners), float)

    def reactions(self, extents):
        values = self.net @ extents
        s = source()
        return {s.ids[k]: float(values[k]) for k in np.flatnonzero(values)}


def requirement(d, p):
    """Each client is a chemical vector, *not* a duplicate biomass sink."""
    s = source()
    q = np.zeros((len(s.mids), len(LOADS)))
    total = d.request.cyt_aa.sum()
    aa = d.request.cyt_aa / total if total > 0 else np.zeros(len(AA))
    for name, value in zip(AMINO_NAMES.values(), aa, strict=True):
        q[s.by_name[name + "[c]"], 0] = value
    # The MAR07285 acceptor is an Asn on an already translated chain.
    # Count the high-mannose precursor transfer, no extra free Asn.
    transfer = p.glycan_occupancy * d.request.glycan_sites / total if total > 0 else 0.0
    q[s.met["MAM00140r"], 0] = transfer + p.extra_glycans_per_aa
    q[s.met["MAM00198r"], 0] = -q[s.met["MAM00140r"], 0]
    # Human-GEM MAR10063 relative lipid composition. PC itself is already
    # manufactured by the kinetic adapter. Add only its eight companions.
    mix = s.column("MAR10063")
    pc = mix.pop("MAM02684c")
    measured = LIPIDS[p.lipid_profile]
    for mid, coefficient in mix.items():
        if coefficient < 0:
            ratio = measured.get(mid, coefficient / pc)
            q[s.met[mid], 1] = p.membrane_complement * ratio
    # fmol per new cell. Expand the host NAD(H) inventory as oxidized
    # NAD exactly once. The live redox variable and turnover remain
    # solely in metabolism.py. Do not add a whole-cell NAD measurement.
    # See genome_data/cofactors/hela_cofactor_pools.csv and README.
    # Chen 2016 matrix NAD pair and whole-cell CoASH + acetyl-CoA.
    # Stern 2023 whole-cell NADP(H), mM times current cell pL.
    # Allgood 1990 PLP, nmol/mg * assumed 70% cytosolic share of
    # current protein pg. Chiabrando 2012 untreated Fig 2A heme and
    # Zhao 2004 parental folate, pmol/mg * pg / 1000. Treat total
    # folates as THF equivalents and pyridine pairs as oxidized forms.
    # Kang 2019 paired whole-cell flavins. Chen extractable FAD was
    # lower (0.02928 fmol). Only TPP uses a 0.010 fmol assumption.
    mass = d.request.stock_pg
    for k, amount in {
        "NAD+[c]": d.nad + d.nadh,
        "NAD+[m]": 0.20725,
        "NADP+[c]": 0.13567 * d.whole_pl,
        "FAD[c]": 0.217,
        "FMN[c]": 0.155,
        "CoA[c]": 0.07360,
        "pyridoxal-phosphate[c]": 0.175 * 0.70 * mass / 1000,
        "thiamin-PP[c]": 0.01,
        "heme[c]": 6.3 * mass / 1.0e6,
        "THF[c]": 133.0 * mass / 1.0e6,
    }.items():
        q[s.by_name[k], 2] = p.coenzyme_scale * amount
    return q, aa


def exchanges():
    s = source()
    ids = {v["exchange_id"]: k for k, v in FORMULAS.items()}
    ids.update(MAR09083="Cho", MAR09073="NH3", MAR09048="O2")
    # Serum free acyl chains, one *common* reservoir debited for the sum
    # of imports. The assumed mixture can supply any species represented
    # in the release uptake pool. Never charge formulated linoleate twice.
    for key, value in s.column("MAR00012").items():
        mid = s.met[key]
        if value > 0 and mid in s.exchanges:
            rid = s.ids[s.exchanges[mid]]
            ids.setdefault(rid, "FA")
    return {s.rx[k]: v for k, v in ids.items()}


def interfaces():
    """Source amounts exchanged with named stocks on the dynamic side."""
    s = source()
    columns = []

    def add(pairs):
        v = np.zeros(len(s.mids))
        for k, n in pairs.items():
            v[s.by_name[k]] = n
        columns.append(v)

    for sign in (1, -1):
        for name in AMINO_NAMES.values():
            add({name + "[c]": sign})
    for name in PRECURSORS:
        add({name: 1})
    for sub in ("[c]", "[m]"):
        add({k + sub: v for k, v in {"ATP": 1, "ADP": -1, "H+": -1, "Pi": -1, "H2O": 1}.items()})
    # Reduced equivalents turn oxidized partners back over. No pyridine
    # nucleotide can enter the system as mass through this boundary.
    add({"NADPH[c]": 1, "NADP+[c]": -1, "H+[c]": -1})
    add({"NADH[c]": 1, "NAD+[c]": -1, "H+[c]": -1})
    # Explicit local transport only, conserving both mass and charge.
    # Open only to lysosomal digestion, never to energy production.
    add({"H+[l]": -1, "H+[c]": 1})
    return sp.csc_matrix(np.stack(columns, axis=1))


def minimize(prices, eq, rhs, ine, caps, upper):
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Unrecognized options detected: .*threads.*",
            category=OptimizeWarning,
        )
        return linprog(
            prices,
            A_eq=eq,
            b_eq=rhs,
            A_ub=ine,
            b_ub=caps,
            bounds=np.column_stack((np.zeros(len(prices)), upper)),
            method="highs",
            options={
                "threads": 1,
                "primal_feasibility_tolerance": 1.0e-9,
                "dual_feasibility_tolerance": 1.0e-9,
            },
        )


class Genome:
    def __init__(self, enzyme, policy):
        self.policy = policy
        self.s = s = source()
        self.sites = e = Sites(enzyme, policy)
        self.exchanges = ex = exchanges()
        self.assigned = np.array(
            [
                r in ASSIGNED or sub == "Artificial reactions"
                for r, sub in zip(s.ids, s.systems, strict=True)
            ]
        )
        mask = np.array(
            [sub == "Exchange/demand reactions" and j not in ex for j, sub in enumerate(s.systems)]
        )
        self.closed = self.assigned | mask
        # A pair of radical half-reactions (MAR03167 and MAR03265)
        # in the unmodified release can drain two electrons without an
        # acceptor. Apply the same charge criterion to every internal
        # column. Keep all coefficients and offer the upstream scenario.
        self.charge_gap = s.charges @ s.original
        self.unpaired = (np.abs(self.charge_gap) > 1.0e-8) & np.array(
            [sub != "Exchange/demand reactions" for sub in s.systems]
        )
        if not policy.allow_charge_residuals:
            self.closed |= self.unpaired
        self.budget = np.maximum(s.ub, -s.lb) * policy.dry_pg
        self.projected = np.array([s.rx[k] for k in network().id])
        self.bound = np.where(e.sign > 0, s.ub[e.reaction], -s.lb[e.reaction]) * policy.dry_pg
        self.bound[self.closed[e.reaction]] = 0.0
        self.bound[e.unassigned_choices] = 0.0
        self.entry = []
        for j, k in ex.items():
            if k in BUFFER:
                continue
            out = np.where((e.reaction == j) & (e.sign > 0))[0]
            incoming = np.where((e.reaction == j) & (e.sign < 0))[0]
            if k == "NH3":
                self.bound[incoming] = 0.0
                continue
            if k not in SUPPLEMENTS or FORMULAS[k]["role"] != "salt":
                self.bound[out] = 0.0
            self.entry.extend((k, i) for i in incoming)
        self.port = ports = interfaces()
        self.eq = sp.hstack((e.s, ports), format="csc")
        self.ncol = len(e.choices)
        # Extracellular albumin must pass through the finite, delayed
        # lysosomal stock. No extra direct import via reversible MAR05198.
        self.delivery = np.zeros(self.eq.shape[1])
        for rid, sign in (("MAR09730", -1), ("MAR05197", 1)):
            (index,) = np.flatnonzero((e.reaction == s.rx[rid]) & (e.sign == sign))
            if self.bound[index] <= 0:
                raise ValueError("The albumin delivery direction is unavailable")
            self.delivery[index] = 1.0
        self.cyt_aa = [s.by_name[k + "[c]"] for k in AMINO_NAMES.values()]
        lys_aa = [s.by_name[k + "[l]"] for k in AMINO_NAMES.values()]
        self.albumin_aa = s.original[lys_aa, s.rx["MAR05259"]].toarray().ravel()
        if self.albumin_aa.sum() != 609:
            raise ValueError("Expected Human-GEM albumin precursor equivalents")
        # Limit digestion to native proteolysis, ATP recycling, water,
        # phosphate and amino-acid transport, plus actual proton efflux.
        # Otherwise the release can circulate large amounts of ganglioside
        # to export lysosomal H+ in the absence of explicit conductance.
        direct = [
            66,
            1386,
            1650,
            4885,
            4887,
            4907,
            *range(5047, 5068),
            5259,
            7101,
            9047,
            9079,
            11318,
        ]
        self.digest = np.isin(e.reaction, [s.rx[f"MAR{k:05d}"] for k in direct])
        self.ine = sp.hstack(
            (
                sp.vstack((e.cost, e.gross)),
                sp.csr_matrix((e.cost.shape[0] + len(s.ids), ports.shape[1])),
            ),
            format="csc",
        )
        # Strictly positive parsimony price, with a modest surcharge for
        # routes requiring missing enzymes. No thermodynamic interpretation.
        self.price = 1.0 + 0.5 * e.risk
        self.fats = [j for k, j in self.entry if k in ("FA", "linoleate")]
        if self.fats:
            self.ine = sp.vstack(
                (
                    self.ine,
                    sp.csr_matrix(
                        (
                            np.ones(len(self.fats)),
                            (np.zeros(len(self.fats)), self.fats),
                        ),
                        shape=(1, self.eq.shape[1]),
                    ),
                ),
                format="csc",
            )

    def problem(self, d, lin):
        e = self.sites
        upper = self.bound.copy()
        bath = d.medium_mm * 1e9 * d.volume_ml / d.cells / d.interval_h
        for k, j in self.entry:
            limit = 2.5 * d.pyruvate_oxidized if k == "O2" else bath[EXT[k]]
            if k == "linoleate":
                # MAR09035 is both a constituent of the serum acyl
                # supply (MAR00012) and an explicit F12 supplement.
                limit += bath[EXT["FA"]]
            upper[j] = min(upper[j], max(0.0, limit))
        # Two delivery columns are prescribed together outside this LP.
        # Other jobs may neither take the same protein nor bypass capture.
        upper[self.delivery[: self.ncol] > 0] = 0.0
        avail = np.r_[lin.limit[: e.offset], e.bounds(d), self.budget]
        if self.fats:
            avail = np.r_[avail, bath[EXT["FA"]] + bath[EXT["linoleate"]]]
        # Direct amino-acid use is paid by the same free pools as other
        # translation. Higher cost on absent nutrients favors endogenous
        # synthesis. A missing bath never cancels reuse of released protein.
        use = np.array([d.gln_mm if i == Q else d.medium_mm[EXT[k]] for i, k in enumerate(AA)])
        price = np.r_[
            self.price,
            np.where(use > 1e-6, 2.0, 10.0),
            np.full(len(AA), 1.0),
            [4.0, 4.0, 2.0, 2.0, 2.0, 2.0],
            1.0,
            1.0,
            2.0,
            2.0,
            0.5,
        ]
        # Pay a modest penalty for exhausting a catalyst needed by
        # other clients. One fully occupied row has the selection cost
        # of one fmol/h of unweighted throughput. The price affects
        # degenerate routing, the capacity constraints remain exact.
        limits = avail[: e.cost.shape[0]]
        occupancy = e.cost.T @ np.divide(1.0, limits, out=np.zeros_like(limits), where=limits > 0.0)
        price[: self.ncol] += np.minimum(1.0e5, occupancy)
        if self.policy.selection == "spare_gln":
            price[self.ncol + Q] += 4.0
        stock = np.maximum(d.pools, 0.0) / self.policy.buffer_h
        # Free AA uptake into the steady subnetwork also can consume a
        # concurrent delivery. The outer allocator enforces that delivery.
        direct = np.maximum(stock, d.request.cyt_aa + d.request.returned)
        carbon = np.array([d.g6p, d.f6p, d.dhap, d.gap, d.pg3, d.pyruvate])
        budget = lin.limit[lin.names.index("ATP")]
        # NADPH supply from within the complete release only. A NADH
        # draw spends a cytosolic pair in the dynamic redox derivative.
        upper = np.r_[
            upper,
            direct,
            np.full(len(AA), np.inf),
            60.0 * carbon,
            budget,
            min(budget, 30 * d.matrix_atp),
            0.0,
            36000.0 * d.nadh,
            0.0,
        ]
        return price, np.maximum(0.0, upper), np.maximum(0.0, avail)

    def route(self, inputs, job, amount):
        """Attempt the present rate, then search for a feasible fraction."""
        price, upper, limit = inputs
        if not np.any(job):
            return np.zeros(len(price)), 1.0, 0.0
        rate = max(1e-5, amount)
        # Keep tiny micronutrient fractions above the solver tolerance.
        # Scale all rates in the LP together and convert back on output.
        scale = 100.0
        rhs = job * rate * scale
        r = minimize(price, self.eq, rhs, self.ine, limit * scale, upper * scale)
        fraction = 1.0
        if r.status == 2:
            # If a bottleneck binds, maximize the feasible extent before
            # minimizing flux. Do not silently drop an infeasible demand.
            eq = sp.hstack((self.eq, -rhs[:, None]), format="csc")
            ine = sp.hstack((self.ine, sp.csr_matrix((len(limit), 1))), format="csc")
            z = minimize(
                np.r_[np.zeros(len(price)), -1.0],
                eq,
                np.zeros(len(rhs)),
                ine,
                limit * scale,
                np.r_[upper * scale, 1.0],
            )
            if not z.success:
                raise RuntimeError(z.message)
            fraction = min(1.0, max(0.0, z.x[-1]))
            if fraction < 1.0e-7:
                return np.zeros(len(price)), 0.0, 0.0
            fraction *= 1.0 - 1e-6
            r = minimize(price, self.eq, rhs * fraction, self.ine, limit * scale, upper * scale)
        if not r.success:
            raise RuntimeError("Full Human-GEM routing failed: " + r.message)
        v = np.maximum(r.x, 0.0) / (rate * scale * fraction)
        residual = np.max(np.abs(self.eq @ v - job))
        return v, fraction, residual

    def solve(self, d, lin):
        job, aa = requirement(d, self.policy)
        req = d.request
        arrival, digestion = albumin_rates(d, self.policy)
        requests = (req.cyt_aa.sum(), req.membrane + req.repair, req.growth, arrival, digestion)
        problem = self.problem(d, lin)
        routes = [self.route(problem, job[:, i], v) for i, v in enumerate(requests[:3])]
        # The two legs use the same material in different intervals.
        # Preserve the exact source dosage, lysosomal ATP, transport,
        # hydrolase occupancy and the cytosolic destination of each AA.
        stock = self.s.met["MAM01308l"]
        job[stock, 3] = 1.0
        routes.append((self.delivery, 1.0, np.max(np.abs(self.eq @ self.delivery - job[:, 3]))))
        if arrival > 0 or digestion > 0:
            job[stock, 4] = -1.0
            job[self.cyt_aa, 4] = self.albumin_aa
        price, upper, limit = problem
        direct = np.zeros_like(upper)
        direct[: self.ncol] = self.digest * upper[: self.ncol]
        # One ATP->ADP equivalent per scission, from the shared cytosol.
        atp = self.ncol + 2 * len(AA) + len(CARBON)
        direct[atp] = upper[atp]
        direct[-1] = self.policy.lysosomal_protons_s * H / F
        routes.append(self.route((price, direct, limit), job[:, 4], max(arrival, digestion)))
        all_flux = np.column_stack([r[0] for r in routes])
        success = np.array([r[1] for r in routes])
        residual = np.array([r[2] for r in routes])
        e = self.sites
        v = all_flux[: self.ncol]
        u = all_flux[self.ncol :]
        net = e.incidence @ v
        gross = e.gross @ v
        usage = e.cost @ v
        transfer = np.zeros((len(PORTS), len(LOADS)))
        na = len(AA)
        transfer[:na] = u[na : 2 * na] - u[:na]
        if success[0]:
            transfer[:na, 0] += aa
        if success[4]:
            transfer[:na, 4] += job[self.cyt_aa, 4]
        for i, name in enumerate((*CARBON, "ATP", "ATP_m", "NADPH", "NADH", "lysosome_H")):
            transfer[P[name]] = u[2 * na + i]
        for j, k in self.exchanges.items():
            if k not in BUFFER:
                transfer[P[k if k == "O2" else "bath_" + k]] -= net[j]
        # Allocate MAR09035 against the formulated supplement first.
        # Its remaining extent spends the common FA reservoir. The
        # same allocation applies to each client and is capped again
        # at every rate evaluation along with the PC pathway.
        linoleate = transfer[P["bath_linoleate"]]
        use = linoleate @ requests
        amount = d.medium_mm[EXT["linoleate"]] * 1e9 * d.volume_ml / d.cells / d.interval_h
        fraction = min(1.0, amount / use) if use > 0 else 0.0
        transfer[P["bath_FA"]] += (1.0 - fraction) * linoleate
        linoleate *= fraction
        if np.max(residual) > 1.0e-5:
            raise ArithmeticError(f"Whole-network mass residual {residual}")
        # Expose only occupied extra rows in the small, instantaneous LP.
        # Keep each enzyme's total across all participating tasks.
        used = np.flatnonzero(np.any(usage[e.offset :] > 0.0, axis=1))
        choices = tuple((int(i), v[i].copy()) for i in np.flatnonzero(v.any(axis=1)))
        # The amino-acid delivery is already in the named transfers.
        # Keep every other product and acceptor at the composition
        # selected for this interval for an independent S @ flux check.
        job[self.cyt_aa, 0] = 0.0
        job[self.cyt_aa, 4] = 0.0
        products = {self.s.mids[k]: job[k] for k in np.flatnonzero(job.any(axis=1))}
        # At every inner rate, check the SUM of the realized uses.
        # Both directions have the same magnitude bound whenever both
        # are admissible in this release. Use gross throughput.
        affected = np.flatnonzero(np.any(gross, axis=1))
        index = np.r_[self.projected, np.setdiff1d(affected, self.projected)]
        return Quota(
            net,
            gross,
            transfer,
            usage[: e.offset],
            usage[e.offset + used],
            tuple(e.owner[k] for k in used),
            e.available[used],
            tuple(e.names[k] for k in used),
            success,
            residual,
            choices,
            products,
            gross[index],
            index,
            self.budget[index],
        )
