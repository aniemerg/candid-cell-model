"""The only packed-state and per-second interface to the pinned HeLa cell."""

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import BDF, solve_ivp
from scipy.sparse import csc_matrix

from runs.hela import cell as host
from runs.hela import fuel, metabolism, shared
from runs.hela.salvage import Exposure

from .autophagy import Autophagy
from .clearance import Clearance
from .enzymes import Enzymes
from .host_flux import FIELDS, recorded
from .material import (
    EXTRA,
    POOLS,
    RNA_LOSS_H,
    Boundary,
    Policy,
    Structure,
    soluble_stores,
    starting_pools,
)
from .maturation import Maturation
from .network import NAMES, NR, PC, J, network
from .residues import Composition
from .supply import Plan, Result, Supply
from .units import AA, E, H, L, Q
from .units import MOLECULES_PER_FMOL as F

# Separate, read-only integration of extensive flows for balance checks.
# Dynamic stores precede passive totals, so the latter never feed rates.
LEDGER = (
    "other_rna_loss_pmol",
    "pc_loss_pmol",
    "removed_pc_pmol",
    "removed_other_rna_pmol",
    "mrna_pmol",
    "rrna_pmol",
    "other_rna_pmol",
    "membrane_growth_pmol",
    "membrane_repair_pmol",
    "host_aa_pmol",
    "requested_aa_pmol",
    "atp_made_pmol",
    "atp_protein_pmol",
    "atp_background_pmol",
    "atp_paths_pmol",
    "atp_salvage_pmol",
    "charge_added_pmol",
    "oxygen_pmol",
    "nadh_side_fmol",
    "removed_ribosomal_rna_pmol",
    "removed_message_rna_pmol",
    "retired_ribosomal_rna_pmol",
    "retired_message_rna_pmol",
    "unassigned_glu_pmol",
    "atp_processing_pmol",
    "atp_tagging_pmol",
    "path_AMP_pmol",
    "tagging_AMP_pmol",
    "host_AK_pmol",
    "amp_added_pmol",
    "shuttle_NADH_pmol",
    "shuttle_to_path_pmol",
    "foregone_atp_pmol",
    "host_oxygen_offer_pmol",
    "host_atp_offer_pmol",
    "committed_chains_pmol",
    "cleared_chains_pmol",
    "removed_pending_chains_pmol",
    "removed_albumin_pmol",
    "induced_residues_pmol",
    "induced_chains_pmol",
    "induced_leucine_pmol",
    "atp_induced_pmol",
    *FIELDS,
)


class BatchBDF(BDF):
    """Initialize the unused finite-difference workspace on each restart."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # In SciPy 1.18.1 the first difference update can subtract unused
        # np.empty rows before the order-increase estimate is eligible.
        # Zero that scratch space only, without suppressing warnings or
        # changing the initialized state and first derivative.
        history = getattr(self, "D", None)
        if isinstance(history, np.ndarray) and getattr(self, "order", None) == 1:
            history[2:] = 0.0


class Layout:
    def __init__(self, prefix, track_maturation=False):
        self.free = slice(prefix, prefix + len(EXTRA))
        self.pc, self.other_rna = self.free.stop, self.free.stop + 1
        self.stocks = slice(self.other_rna + 1, self.other_rna + 1 + NR)
        self.waiting = slice(self.stocks.stop, self.stocks.stop + len(AA) + 1)
        self.albumin = self.waiting.stop
        self.induction = self.albumin + 1
        self.cd98 = self.induction + 1 if track_maturation else None
        start = self.induction + 1 + int(track_maturation)
        self.paths = slice(start, start + len(NAMES))
        self.made = slice(self.paths.stop, self.paths.stop + len(AA))
        self.lost = slice(self.made.stop, self.made.stop + len(AA))
        self.removed = slice(self.lost.stop, self.lost.stop + len(AA))
        self.polymerized = slice(self.removed.stop, self.removed.stop + 7)
        self.removed_stocks = slice(self.polymerized.stop, self.polymerized.stop + NR)
        self.committed = slice(self.removed_stocks.stop, self.removed_stocks.stop + len(AA))
        self.cleared = slice(self.committed.stop, self.committed.stop + len(AA))
        self.removed_pending = slice(self.cleared.stop, self.cleared.stop + len(AA))
        self.ledger = slice(self.removed_pending.stop, self.removed_pending.stop + len(LEDGER))
        self.size = self.ledger.stop


@dataclass(frozen=True)
class Feed:
    history: host.MediumHistory
    concentration: np.ndarray
    reference: np.ndarray

    def bath(self, state, layout, net, ml):
        return self.concentration - net.external @ (state[layout.paths] - self.reference) / (
            1e6 * ml
        )


@dataclass(frozen=True)
class Allocation:
    adapter: "Adapter"
    state: np.ndarray
    boundary: Boundary
    result: Result
    metabolism: metabolism.Flux
    supply: fuel.Supply
    transcribe: np.ndarray
    growth_ceiling: float
    decay: np.ndarray

    @property
    def extra_retirement(self):
        return self.boundary.request.bulk.retired

    def derivative(self, expr):
        a, x, d, r = self.adapter, self.state, self.boundary, self.result
        y, c, b = a.y, a.cell, a.cell.program
        req, pop = d.request, d.cells / 1000.0  # fmol/cell -> pmol/well
        hazard = c.config.survival.hazard(x[host.ADAPTED]) if c.config.survival else 0.0
        pc, other = x[y.pc], x[y.other_rna]
        repair = req.repair * r.repair
        extra_rna = req.other_renewal * r.renewal + a.structure.other * expr.growth
        phase, _, energy, _ = c.snapshot(x)
        rrna = a.structure.rrna * phase[2, a.structure.r]
        messages = b.messages.rates(phase[0], expr.growth, self.transcribe, self.decay)
        message = a.message_stock(x, phase[0])
        # Host growth is clamped only after protein production. Report
        # disposal of dead-cell material separately from intrinsic loss.
        charge = host._currency(energy)
        actual = self.metabolism.channel.base
        ups = req.ups
        per_cell = np.array(
            (
                RNA_LOSS_H * other,
                a.policy.pc_loss_h * pc,
                hazard * pc,
                hazard * other,
                req.message.sum() * r.transcription,
                req.ribosomal.sum() * r.scale,
                extra_rna,
                a.structure.pc * expr.growth,
                repair,
                expr.residues_s * H / F,
                req.raw_aa.sum(),
                H * (self.metabolism.net_atp + actual.mitochondrial_atp),
                expr.residues_s * (4 * H / F),
                r.fixed_atp,
                r.fuel_draw,
                0.0,
                charge * (expr.growth - hazard),
                H * actual.oxygen,
                0.0,
                hazard * rrna,
                hazard * message,
                rrna * b.intrinsic[a.structure.r],
                messages.degradation_h @ a.nt_per_message,
                d.glu_boundary,
                req.processing,
                req.tagging,
                a.net.amp_release @ r.paths,
                req.tagging / 2.0,
                d.adenylate_kinase,
                energy.cyt_amp * (expr.growth - hazard),
                d.shuttle_nadh,
                r.diverted_nadh,
                r.foregone_atp,
                d.oxygen_used,
                d.atp_made,
                ups.committed_chains,
                ups.cleared_chains,
                hazard * ups.pending_chains,
                hazard * x[y.albumin],
                req.bulk.residues.sum(),
                req.bulk.chains,
                req.bulk.residues[L],
                req.bulk.atp,
                *recorded(self.metabolism),
            )
        )
        totals = per_cell * pop
        # This redox identity is per cell, with a separate dilution term.
        totals[a.nadh_index] = a.net.nadh @ r.paths
        maturation = ()
        if a.maturation is not None:
            maturation = (a.maturation.derivative(x[y.cd98], phase[2], expr, req, r),)
        return np.concatenate(
            (
                r.pool_change[POOLS] - expr.growth * x[y.free],
                [
                    r.paths[PC] - (a.policy.pc_loss_h + expr.growth) * pc,
                    extra_rna - (RNA_LOSS_H + expr.growth) * other,
                ],
                r.stock_change - expr.growth * x[y.stocks],
                ups.committed - ups.cleared - expr.growth * x[y.waiting][:-1],
                [ups.committed_chains - ups.cleared_chains - expr.growth * x[y.waiting][-1]],
                [
                    r.paths[J["whole_albumin_in"]]
                    - r.paths[J["whole_albumin_digest"]]
                    - expr.growth * x[y.albumin],
                    req.bulk.dsignal,
                ],
                maturation,
                r.paths * pop,
                r.made * pop,
                req.retired * pop,
                hazard * d.pools * pop,
                r.polymerized[:7] * pop,
                hazard * d.stocks * pop,
                ups.committed * pop,
                ups.cleared * pop,
                hazard * ups.pending * pop,
                totals,
            )
        )


@dataclass(frozen=True)
class Window:
    adapter: "Adapter"
    feed: Feed
    interval_h: float
    plan: Plan

    def allocate(self, **args):
        a = self.adapter
        d = a.boundary(feed=self.feed, interval_h=self.interval_h, **args)
        r = a.solver.allocate(d, self.plan)
        n, req = a.net, d.request
        h = args["supply"]
        s = replace(
            h,
            elon=h.elon * r.scale,
            uptake=r.gln_in / H,
            amide=r.amide / H,
            glutamine_use=(r.made[Q] - req.returned[Q]) / H,
            glutamate_use=(r.made[E] - req.returned[E]) / H,
            glutamate_loss=r.glutamate_other / H,
        )
        m = args["metabolism"]
        f = m.channel.base
        # Replace the nonspecific three-carbon drain, retaining only any
        # unassigned remainder. Actual upstream withdrawals occur in rhs.
        upstream = a.upstream @ r.paths
        direct = n.pyruvate @ r.paths
        other = max(0.0, H * f.pyruvate_biosynthesis - upstream - direct)
        # Keep the original ATP -> AMP and ATP -> ADP split for translation.
        # Book total ATP equivalents for the host charge identity. The
        # derivative below restores AMP release from other processes.
        # GTP, CTP and PPi recycling are internal to the path costs.
        adjusted = replace(
            f,
            residues_s=f.residues_s * r.scale,
            # PYCR and NNT divert shuttled reducing equivalents before
            # respiration. Keep their original cytosolic NADH debit and
            # release the unneeded respiratory capacity unused.
            oxygen_from_glucose=f.oxygen_from_glucose - 0.5 * r.diverted_nadh / H,
            mitochondrial_atp=f.mitochondrial_atp - r.foregone_atp / H,
            translation_atp_to_amp=f.translation_atp_to_amp * r.scale,
            translation_atp_to_adp=f.translation_atp_to_adp * r.scale,
            other_cyt_atp_to_adp=(d.basal_cyt + req.retirement_cost + n.cyt_cost @ r.paths) / H,
            matrix_atp_to_adp=(d.basal_matrix + n.matrix_cost @ r.paths) / H,
            pyruvate_biosynthesis=(direct + other) / H,
        )
        # Preserve the remaining O2 and its single host ATP yield. In the aggregate
        # respiratory channel displace 0.5/2.5 pyruvate per DHODH
        # quinol or new matrix NADH from the citrate shuttle and PDH.
        m = replace(
            m,
            channel=replace(m.channel, base=adjusted),
            pyruvate_oxidation=m.pyruvate_oxidation - 0.2 * (a.solver.respiratory @ r.paths) / H,
        )
        # Optional QTRT transit interprets the input as desired cytosolic
        # arrivals, then compensates for loss by growth dilution on entry.
        # Ask instead for the arrivals funded by the paid gross entry.
        transcribe = args["transcribe"] * r.transcription
        if a.cell.transit_slice is not None:
            transcribe[a.cell.transit_indices] *= a.entry_factor(
                args["requested_growth"]
            ) / a.entry_factor(r.growth)
        return Allocation(a, args["state"], d, r, m, s, transcribe, r.growth, args["inputs"].decay)


def shared_cell(cells=50000.0, volume_ml=5 / 3):
    return host.Cell(
        shared.configure(
            host.CellConfig(
                well=Exposure(base_nm=0, initial_cells=cells, medium_ml=volume_ml),
                finite_glucose=True,
                finite_organic_acids=True,
            )
        )
    )


class Adapter:
    def __init__(self, cell, policy=Policy(), *, cd98_retained=None):
        if (
            cell.fuel is None
            or not cell.fuel.p.finite
            or cell.met.path is None
            or not cell.config.finite_glucose
        ):
            raise ValueError("Use the shared HeLa configuration in batch mode")
        self.cell, self.policy, self.net = cell, policy, network()
        b = cell.program
        self.composition = Composition(b)
        self.structure = Structure(b, policy)
        self.clearance = Clearance(b, self.composition, policy)
        self.autophagy = Autophagy(b, policy)
        self.enzymes = Enzymes(b, policy.kinetics, policy.lars_assay)
        self.solver = Supply(self.enzymes, policy)
        self.maturation = None
        if cd98_retained is not None:
            if not policy.genome:
                raise ValueError("CD98 maturation requires full glycan chemistry")
            self.maturation = Maturation(b, cd98_retained)
        self.y = Layout(cell.size, self.maturation is not None)
        # The host remains opaque. Of our extensive totals, only paths
        # used in the current medium balance can influence future rates.
        # Avoid a finite-difference rate call for each passive column.
        dependencies = np.ones((self.y.size, self.y.size), dtype=bool)
        dependencies[:, self.y.paths] = np.any(self.net.external, axis=0)
        dependencies[:, self.y.made.start :] = False
        self.sparsity = csc_matrix(dependencies)
        self.initial = np.zeros(self.y.size)
        self.initial[: cell.size] = cell.start
        self.initial[self.y.pc] = self.structure.pc
        self.initial[self.y.waiting] = self.clearance.initial(cell.snapshot(self.initial)[0][2])
        self.volume = cell.config.energy.cell_pl
        self.initial[self.y.free] = starting_pools(self.volume, policy.pool_source)
        self.target = self.free(self.initial)
        self.stock_target = soluble_stores(self.volume, b.c.size_scale, policy)
        self.initial[self.y.stocks] = self.stock_target
        self.upstream = self.net.upstream
        self.nadh_index = LEDGER.index("nadh_side_fmol")
        self.kinase_index = self.y.ledger.start + LEDGER.index("atp_salvage_pmol")
        self.tag_index = self.y.ledger.start + LEDGER.index("tagging_AMP_pmol")
        self.nt_per_message = self.structure.nt_per_message
        self.message_fmol = self.nt_per_message * b.messages.copies
        self.initial_message = self.message_stock(self.initial, cell.snapshot(self.initial)[0][0])
        # Price mature-length equivalents on entry, including in-flight
        # templates once. Their export is then an internal transfer.
        self.structure.other -= self.initial_message - self.message_fmol.sum()
        self.initial[self.y.other_rna] = self.structure.other

    def message_stock(self, state, cytosolic):
        nt = self.message_fmol @ cytosolic
        stages = self.cell.transit_stocks(state)
        if stages is not None:
            nt += self.nt_per_message[self.cell.transit_indices] @ stages.sum(axis=1)
        return nt

    def entry_factor(self, growth):
        transit = self.cell.config.qtrt_rna
        return transit.flux(
            np.zeros(transit.shape), np.ones(transit.shape[0]), growth
        ).recruited_copies_h

    def free(self, x):
        pools = np.empty(len(AA))
        pools[POOLS] = x[self.y.free]
        pools[Q], pools[E] = x[host.FUEL][:2]
        return pools

    def renew(self, x, bath, *, previous=host.MediumHistory()):
        # Same offsets as Trace.continue_with(renew_carbon=True). No reset
        # of soluble inventories, protein, q/Q, cell count or prior ledgers.
        history = replace(
            previous,
            glucose=x[host.POS["glucose_net_pmol"]],
            lactate=x[host.POS["lactate_out_pmol"]],
            pyruvate=x[host.BIO][metabolism.J["pyruvate_out_pmol"]],
            glutamine=x[host.FUEL][fuel.J["glutamine_in_pmol"]],
        )
        return Feed(history, np.asarray(bath).copy(), x[self.y.paths].copy())

    def boundary(
        self,
        *,
        cell,
        time_h,
        state,
        inputs,
        cells,
        speed,
        requested_growth,
        demand_s,
        transcribe,
        supply,
        metabolism,
        interval_h,
        feed,
    ):
        a, p, x, b = self.y, self.policy, state, cell.program
        phase, mt, e, _ = cell.snapshot(x)
        m, s = metabolism, supply
        f, ox = m.channel.base, m.amino_acid
        availability = f.residues_s / demand_s if demand_s > 0 else 0.0
        if cell.transit_slice is not None:
            transcribe = transcribe.copy()
            transcribe[cell.transit_indices] *= self.entry_factor(requested_growth)
        ups = self.clearance.flux(phase[2], inputs.activity, x[a.waiting], e.cyt_atp, self.volume)
        pools = self.free(x)
        bulk = self.autophagy.flux(
            phase[2], inputs.activity, x[a.induction], pools[L], self.target, e.cyt_atp, self.volume
        )
        req = self.structure.requests(
            b,
            self.composition,
            phase[2],
            mt,
            speed,
            requested_growth,
            transcribe,
            availability,
            x[a.other_rna],
            x[a.pc],
            p,
            phase[0],
            inputs.decay,
            ups,
            bulk,
        )
        surface = 1.0
        if self.maturation is not None:
            surface = self.maturation.competence(x[a.cd98], phase[2])
        active, capacity, snat2 = self.enzymes.active(phase[2], inputs.activity, surface)
        # Reuse the host AK1 stock and its already normalized capacity.
        # The initial finite-ATP drive can occupy most of this budget.
        capacity[self.enzymes.i["AK1"]] = H * cell.energy.base.ak_vmax * s.kinase
        forms = cell.met.path.speciate(e, x[host.LOWER])
        # Host metabolism.py lumps interconverting G6P + F6P. Transfer
        # its measured baseline ratio (Choe et al. Data S1) to each
        # time point. Both draws hit the same host amount exactly once.
        hexose = max(0.0, x[host.BIO][0])
        f6p = hexose * (0.0716 / (0.0815 + 0.0716))
        ml = cell.well.medium_ml
        glucose = inputs.condition.glucose_mM - (
            x[host.POS["glucose_net_pmol"]] - feed.history.glucose
        ) / (ml * 1e6)
        return Boundary(
            time_h=time_h,
            interval_h=interval_h,
            cells=cells,
            volume_ml=ml,
            whole_pl=self.volume,
            amino_pl=cell.fuel.vol,
            medium_mm=np.maximum(feed.bath(x, a, self.net, ml), 0.0),
            gln_mm=s.bath,
            glucose_mm=max(0.0, glucose),
            oxygen_mm=inputs.condition.oxygen_mM,
            pools=pools,
            target=self.target,
            active=active,
            capacity=capacity,
            stocks=x[a.stocks],
            stock_target=self.stock_target,
            lysosomal_albumin=max(0.0, x[a.albumin]),
            snat2=snat2,
            request=req,
            gln_transport=H * s.uptake,
            gls=H * s.gls,
            aspartate=H * ox.aspartate,
            deamination=H * ox.deamination,
            glu_boundary=H * s.glutamate_loss * (1 - p.reassign_glu),
            pyruvate_oxidized=H * m.pyruvate_oxidation,
            pyruvate=max(0.0, e.pyruvate),
            g6p=hexose - f6p,
            f6p=f6p,
            dhap=forms.dhap,
            gap=forms.gap,
            pg3=forms.pg3,
            nadh=max(0.0, x[host.BIO][3]),
            nad=max(0.0, cell.met.total_nad - x[host.BIO][3]),
            adenylate_kinase=H * f.adenylate_kinase_forward,
            cyt_atp=max(0.0, e.cyt_atp),
            matrix_atp=max(0.0, e.matrix_atp),
            atp_made=H * (m.net_atp + f.mitochondrial_atp),
            basal_cyt=H * f.other_cyt_atp_to_adp * (1 - p.reassign_cyt),
            basal_matrix=H * f.matrix_atp_to_adp * (1 - p.reassign_matrix),
            oxygen_used=H * f.oxygen,
            shuttle_nadh=H * m.shuttle,
            atp_per_o2=f.mitochondrial_atp / f.oxygen if f.oxygen > 0.0 else 0.0,
            owner_scale={
                **dict(
                    zip(
                        b.names,
                        (np.maximum(0.0, phase[2] * inputs.activity) * b.c.size_scale).tolist(),
                        strict=True,
                    )
                ),
                "mitochondrial_translation": float(max(0.0, mt) * b.c.size_scale),
            },
        )

    def prepare(self, t, x, interval, condition, feed, *, ranges=False):
        c = self.cell
        u = replace(c.controls(condition), history=feed.history)
        # Pure snapshot of the host before any additional limit or debit.
        initial = c.rhs(t, x, u, expose=True)
        phase, _, energy, _ = c.snapshot(x)
        speed, rate = c.program.demand(
            phase[1], initial.fractions, requested_growth=initial.requested_growth
        )
        transcription = c.expression_request(t, x, u, energy, initial.glucose_mM)[1]
        d = self.boundary(
            cell=c,
            time_h=t,
            state=x,
            inputs=u,
            cells=c.well.initial_cells * x[host.POS["population"]],
            speed=speed,
            requested_growth=initial.requested_growth,
            demand_s=rate,
            transcribe=transcription,
            supply=initial.supply,
            metabolism=initial.metabolism,
            interval_h=interval,
            feed=feed,
        )
        plan = self.solver.plan(d, ranges=ranges)
        return replace(u, resources=Window(self, feed, interval, plan))

    def rhs(self, t, x, u):
        out = self.cell.rhs(t, x, u)
        # Convert the already-realized well fluxes to the host rates once.
        # No mutable cache or bath updates occur on a trial solver step.
        scale = self.cell.well.initial_cells * x[host.POS["population"]] / 1000.0
        rates = out[self.y.paths] / scale
        out[host.BIO][0] -= self.net.hexose @ rates
        out[host.ENERGY][7] -= 0.5 * (self.net.triose @ rates)
        out[host.LOWER][1] -= self.net.pg3 @ rates
        out[host.BIO][3] += self.net.nadh @ rates
        # Replace 2 ATP -> 2 ADP by ATP -> AMP for the corresponding
        # substrate activations. Neither total adenine nor high-energy
        # bond count changes in this correction. The one host AK rate
        # must then clear the resulting AMP using the actual stocks.
        released = self.net.amp_release @ rates + out[self.tag_index] / scale
        out[host.ENERGY][0] += released
        out[host.ENERGY][1] -= 2 * released
        out[host.ENERGY][2] += released
        out[self.kinase_index] = out[host.POS["salvage_atp_fmol"]] * scale
        return out

    def advance(self, x, t, times, u, *, rtol=2e-6):
        result = solve_ivp(
            self.rhs,
            (t, times[-1]),
            x,
            t_eval=times,
            args=(u,),
            method=BatchBDF,
            rtol=rtol,
            atol=rtol * 0.001,
            jac_sparsity=self.sparsity,
        )
        if not result.success or not np.isfinite(result.y).all():
            raise RuntimeError(f"Invalid trajectory at {t:g} h: {result.message}")
        return result.y.T, result.nfev
