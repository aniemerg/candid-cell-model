"""Joint HeLa projection of SC03, integrated in physical time.

One average cell in a proliferating culture. A single stock of each
explicit protein supplies the active populations in expression, energy
and tRNA processing. Growth dilutes cellular concentrations and expands
the number of cells drawing on finite q/Q. Glucose and oxygen are buffered
unless a finite glucose supply is requested. Generic pool maintenance
outside these processes is an open boundary, not nutrient closure.

All integrated time is hours. Intracellular q species are reference U
(0.94 amol at the default cytosol), adenylates and carbon intermediates
are fmol/cell, and catalyst states are in U. Expression variables are
fractions of named, fixed copy-number scales. Accumulated well amounts
are in pmol. See stock_map for the explicit SC03 inventory projection.
"""

from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field, replace
import math
from time import perf_counter

import numpy as np
from scipy.integrate import solve_ivp

from . import q_oxygen, survival as mortality, hif, glucose_transport, q_surface
from . import salvage as s
from . import energetics as en
from . import metabolism as met
from . import lower, fuel as amino, crowding as regulation, adaptation as stress
from .metabolism import GENES, NAMES, I, N
from .context import Context
from .decoding import RATE_RATIO
from .expression import (
    Program,
    ExpressionConfig,
    ExpressionFlux,
    phenotype,
    polysomal_fraction,
)
from .profile import scaled_profile
from . import qtrt
from .qtrt_rna import GENES as QTRT_GENES, QtrtRNA, QtrtRNAFlux
from .unified import Unified, Coupling


_trace_listener = ContextVar("hela_trace_listener", default=None)


@contextmanager
def listen(listener):
    """Collect run statistics without retaining past cells or changing protocols."""
    token = _trace_listener.set(listener)
    try:
        yield
    finally:
        _trace_listener.reset(token)

# Each component has its own native physical units. Conversion occurs
# only at these interfaces. No glucose reaction is applied a second time.
RNA = slice(0, 3 * N)
MT = RNA.stop
ENERGY = slice(MT + 1, MT + 1 + len(en.fields(en.EnergyState)))
Q = slice(ENERGY.stop, ENERGY.stop + len(s.STATES))
AFTER = (
    "tgt_u",
    "surface_slc35f2_u",
    "surface_glut1_u",
    "ldha_a4_u",
    "population",
    "adjusted_ready_u",
    "glucose_net_pmol",
    "lactate_out_pmol",
    "other_pyruvate_pmol",
    "glucose_oxygen_pmol",
    "reserve_oxygen_pmol",
    "growth_carbon_pmol",
    "glycolytic_atp_fmol",
    "oxidative_atp_fmol",
    "translation_atp_fmol",
    "other_atp_fmol",
    "salvage_atp_fmol",
    "new_protein_pg",
    "lost_protein_pg",
    "formed_residues",
    "cell_hours",
    "ATP_permissive_hours",
)
POS = {name: Q.stop + i for i, name in enumerate(AFTER)}
BIO = slice(Q.stop + len(AFTER), Q.stop + len(AFTER) + len(met.STATE))
LOWER = slice(BIO.stop, BIO.stop + 2)
SIZE = LOWER.stop
# Preserve the packed SC03 HeLa state and trajectories unless an
# extended program is requested. RNA is then stored in two slices.
MORE = slice(SIZE, SIZE + 3 * len(amino.NEW))
FUEL = slice(MORE.stop, MORE.stop + len(amino.STATE))
ADAPTED = FUEL.stop
MORTALITY = slice(ADAPTED + 1, ADAPTED + 1 + len(mortality.NAMES))

# In the HeLa projection the measured effective catalytic assembly rate
# of a single LDHA tetramer is not known. Adopt the structural rule from
# l03_ldha, one tetramer per four matured chains. A 1 h residence is an
# assumption. The remaining LDHA chains include other assemblies.
LDHA_MATURATION_H = 1.0
# Effective internalization for both surface pools. Choose forward delivery
# from the measured whole-chain constraint and reference surface fraction.
# Numerical value borrowed from SC03 l08_glut1's illustrative loss scale.
ENDOCYTOSIS_H = 0.1


@dataclass(frozen=True)
class Condition:
    """Fixed inputs for one time interval, including direct interventions.

    Transcription scales formation of new mRNA. Initiation changes new
    translation starts, allowing already loaded ribosomes to run off.
    Catalytic activity changes no protein count. Factors are relative.
    """

    glucose_mM: float = 10.0
    glutamine_mM: float = 2.0
    oxygen_mM: float = 0.2
    lactate_mM: float = 0.0
    pyruvate_mM: float = 0.0
    initiation: float = 1.0
    transcription_scale: float = 1.0
    decay: tuple[tuple[str, float], ...] = ()
    template_activity: float = 1.0
    transcription: tuple[tuple[str, float], ...] = ()
    loading: tuple[tuple[str, float], ...] = ()
    activity: tuple[tuple[str, float], ...] = ()
    # Final transcription multipliers reached by an exponential induction
    # from unity. The clock runs from culture time zero and survives feeds.
    induction: tuple[tuple[str, float], ...] = ()
    induction_h: float = 0.0
    hif_driver: bool = False
    egf_ng_ml: float = 0.0
    ip3_uM: float = 0.0

    def __post_init__(self):
        if (
            not all(
                math.isfinite(x) and x >= 0.0
                for x in (
                    self.glucose_mM,
                    self.glutamine_mM,
                    self.lactate_mM,
                    self.pyruvate_mM,
                    self.oxygen_mM,
                    self.initiation,
                    self.transcription_scale,
                    self.template_activity,
                    self.induction_h,
                    self.egf_ng_ml,
                    self.ip3_uM,
                )
            )
            or self.template_activity > 2.0
            or (self.induction and self.induction_h == 0.0 and not self.hif_driver)
            or (self.hif_driver and any(v < 1.0 for _, v in self.induction))
        ):
            raise ValueError("Use nonnegative conditions and feasible fractions")
        # Membership depends on the selected Program. Cell.controls checks
        # it before any trajectory, including the targets added by promotion.
        for controls in (self.transcription, self.induction, self.decay, self.loading, self.activity):
            names = [g for g, v in controls]
            if len(names) != len(set(names)) or any(
                not g or not math.isfinite(v) or v < 0.0 for g, v in controls
            ):
                raise ValueError(f"Invalid intervention {controls}")


@dataclass(frozen=True)
class CellConfig:
    well: s.Exposure = field(default_factory=lambda: s.Exposure(base_nm=10.0))
    # Explicit return to medium, S9 q development scenario. See the
    # failure on S10. A short-pulse alternative uses s.Salvage().
    kinetics: s.Salvage = field(default_factory=lambda: s.Salvage(q_export_h=1.8))
    trna_scale: float = 1.0
    translation: ExpressionConfig = field(default_factory=ExpressionConfig)
    # Choe HeLa whole-cell extraction, 25 mM glucose. High glucose
    # reference for the revised projected cell. See metabolism.Parameters.
    energy: en.EnergyParameters = field(
        default_factory=lambda: en.EnergyParameters(pyruvate_reference_mM=0.06574382)
    )
    metabolism: met.Parameters | None = field(default_factory=met.Parameters)
    lower_path: lower.Parameters | None = None
    fuel: amino.Parameters | None = None
    growth_limit: regulation.Limit | None = None
    glucose_carrier: glucose_transport.Carrier | None = None
    adaptation: stress.Parameters | None = None
    q_respiration: q_oxygen.Parameters | None = None
    survival: mortality.Parameters | None = None
    finite_organic_acids: bool = False
    matrix_hk: float = 0.25  # exploratory, Depaoli Fig 2I control amplitude
    history: str = "HG"
    finite_glucose: bool = False
    start_fractions: tuple[float, ...] = (0.0,) * 6
    glucose_support: glucose_transport.GrowthSupport | None = None
    q_redistribution: q_surface.Redistribution | None = None
    qtrt_delivery: qtrt.QtrtDelivery = field(default_factory=qtrt.QtrtDelivery)
    qtrt_rna: QtrtRNA | None = None
    unified: Unified | None = None


@dataclass(frozen=True)
class MediumHistory:
    """Offsets in pmol at the last carbon-medium change plus all extra q/Q."""

    glucose: float = 0.0
    glutamine: float = 0.0
    lactate: float = 0.0
    pyruvate: float = 0.0
    extra_q: float = 0.0
    extra_Q: float = 0.0
    ammonium: float = 0.0


@dataclass(frozen=True)
class Inputs:
    condition: Condition
    write_rna: np.ndarray
    decay: np.ndarray
    load: np.ndarray
    activity: np.ndarray
    kinase: float
    induced_delta: np.ndarray | None = None
    history: MediumHistory = MediumHistory()
    # Optional immutable resource plan for one accepted integration interval.
    # An external driver owns any additional state after the host prefix.
    resources: object | None = None


@dataclass(frozen=True)
class Rates:
    expression: ExpressionFlux
    energy: en.ChannelEnergyFluxes
    glucose_mM: float
    enzyme: s.Catalysts
    kinase_fmol_h: float
    available: float
    ribosomes: np.ndarray
    assembled: tuple[float, float, float, float]
    fractions: np.ndarray
    metabolism: met.Flux | None
    supply: amino.Supply | None
    requested_growth: float
    transcription: np.ndarray
    response: stress.Response | None
    q_response: q_oxygen.Response | None
    qtrt1_delivery: qtrt.DeliveryFlux
    exchange_pmol_h: float
    transit: QtrtRNAFlux | None
    unified: dict | None = None
    decay: np.ndarray | None = None
    allocation: object | None = None


def _carbon(x):
    """fmol of three-carbon equivalents in the explicit cellular pools."""
    return 2 * (x.free_glucose + x.phosphorylated_glucose) + x.pyruvate


def _currency(x):
    """High-energy phosphate equivalents relative to AMP, fmol per cell."""
    return 2 * (x.cyt_atp + x.matrix_atp) + x.cyt_adp + x.matrix_adp


class Cell:
    """Average-cell dynamics. Integrate with integrate() or call rhs directly."""

    def __init__(self, config=CellConfig()):
        self.config = config
        self.well = w = config.well
        self.context = c = w.c
        extended = config.fuel is not None
        self.size = FUEL.stop if extended else SIZE
        if config.q_respiration is not None and (not extended or config.metabolism is None):
            raise ValueError("The q respiration option requires explicit fuel and carbon pathways")
        if config.adaptation is not None:
            if not extended:
                raise ValueError(
                    "The adaptation scenario requires explicit energy and glutamine supply"
                )
            self.size += 1
        if config.survival is not None:
            if config.adaptation is None or config.metabolism is None:
                raise ValueError("Viable-count scenarios require nutrient adaptation and fuel")
            self.size = MORTALITY.stop
        self.immature_index = None
        if config.qtrt_delivery.folding_h is not None:
            self.immature_index = self.size
            self.size += 1
        self.transit_slice = None
        if config.qtrt_rna is not None:
            self.transit_indices = np.array([I[g] for g in QTRT_GENES])
            self.transit_slice = slice(self.size, self.size + math.prod(config.qtrt_rna.shape))
            self.size = self.transit_slice.stop
        if config.unified is not None and not extended:
            raise ValueError("The unified preparation requires the shared glutamine program")
        promoted = config.unified.extras() if config.unified else ()
        self.program = b = Program(
            c,
            config.translation,
            extra=met.EXTENDED + promoted if extended else met.EXTRA,
            template_tpm=config.unified.template_tpm() if config.unified else (),
            fallback_template=config.unified.fallback_template if config.unified else None,
            active_overrides=met.active_overrides(config.translation, extended),
            # Study maximum after HeLa mass normalization, O94925 row
            # in frozen/abundance/copies.csv.gz. Sensitivity only.
            copy_targets=(("GLS", 231026.2946),)
            if extended and config.fuel.capacity == "high"
            else (),
        )
        self.indices = {g: i for i, g in enumerate(b.names)}
        # All core offsets survive an expanded expression program. One
        # explicit map is used for initialization, derivatives and restarts.
        positions = np.arange(RNA.stop)
        if extended:
            positions = np.r_[positions, MORE.start:MORE.stop, self.size:self.size + 3 * len(promoted)]
            self.size += 3 * len(promoted)
        self.phase_indices = positions.reshape(3, len(b.names))
        self.profile = scaled_profile(config.trna_scale)
        self.pools = np.array(self.profile.pulse.pools)
        self.sugar = s.Chemistry(w, config.kinetics, self.profile)
        self.energy = en.make_channel_energy_model(
            config.energy, history=config.history, matrix_hk_fraction=config.matrix_hk
        )
        # Copy and activity scales fixed in the reference. Protein changes
        # propagate into flux through these amounts, not a re-normalization.
        self.protein_u = b.chains / c.copies_per_u
        self.hkr = Context().amount("HK1") + Context().amount("HK2")
        reference = en.TwoStateParameters()
        y = Context()
        self.frac_q = self.profile.carrier_fraction
        self.frac_glc = reference.glut1_reference / y.copies("SLC2A1")
        self.frac_a4 = 4.0 * reference.ldha_reference / y.copies("LDHA")
        self.a4_eligible = self.frac_a4 * (1 + y.loss("LDHA") / LDHA_MATURATION_H)
        self.met = None
        self.fuel = None
        if extended and config.metabolism is None:
            raise ValueError("Glutamine oxidation requires redox and carbon pools")
        if config.lower_path is not None and config.metabolism is None:
            raise ValueError("Lower glycolysis requires the redox and carbon pools")
        if config.metabolism is not None:
            model = self.energy.base
            state = replace(
                model.initial,
                phosphorylated_glucose=config.metabolism.fbp_mM * model.parameters.cell_pl,
            )
            self.energy = replace(self.energy, base=replace(model, initial=state))
            self.met = met.Model(
                config.metabolism,
                self.energy,
                b,
                self.a4_eligible,
                reference.ldha_reference,
                config.lower_path,
            )
        if extended:
            self.fuel = amino.Model(config.fuel, b, self.energy.base)
        self.k_surface = np.array([y.intrinsic(g) for g in ("SLC35F2", "SLC2A1")])
        self.f_surface = np.array([self.frac_q, self.frac_glc])
        self.delivery = (
            (ENDOCYTOSIS_H + self.k_surface + y.growth) * self.f_surface / (1.0 - self.f_surface)
        )
        self.surface_index = np.array([I["SLC35F2"], I["SLC2A1"]])
        self.tgt_loss = max(c.intrinsic("QTRT1"), c.intrinsic("QTRT2"))
        self.knockout = {"QTRT1_KO": "QTRT1", "QNG1_KO": "QNG1", "SLC35F2_KO": "SLC35F2"}.get(
            w.genotype
        )
        self.coupling = Coupling(self) if config.unified is not None else None
        if self.coupling is not None:
            self.size = self.coupling.stop
        self.start = self.initial()
        self.q_total = s.inventory(self.start[Q], w.scale(0.0))
        self.net_protein0 = self.snapshot(self.start)[0][2] @ b.mass + b.mt_mass
        self.atp0 = self.energy.base.initial.cyt_atp
        self.half_atp = (
            config.energy.atp_half_mM
            * config.energy.cell_pl
            * (1.0 - config.energy.matrix_volume_fraction)
        )
        self.hn_share = phenotype()[1]

    def snapshot(self, state):
        return state[self.phase_indices], state[MT], en.EnergyState.from_vector(state[ENERGY]), state[Q]

    def immature_qtrt1(self, state):
        return 0.0 if self.immature_index is None else state[self.immature_index]

    def transit_stocks(self, state):
        """In-flight copies per living cell, separate from usable templates."""
        if self.transit_slice is None:
            return None
        return state[self.transit_slice].reshape(self.config.qtrt_rna.shape)

    def qtrt_chains(self, totals, tgt_u, immature_u):
        """Partition the paid-for chain totals in U, retaining signed free pools."""
        return qtrt.partition(
            totals[I["QTRT1"]], totals[I["QTRT2"]], immature_u, tgt_u, self.context.accessible_tgt
        )

    def tgt_rates(self, first, second, growth):
        return (
            self.context.pairing * first.free_u * second.free_u,
            (self.tgt_loss + growth) * first.bound_u,
        )

    def controls(self, condition=Condition()):
        if (condition.egf_ng_ml or condition.ip3_uM) and (self.coupling is None or self.coupling.cfg.scope == "redox"):
            raise ValueError("EGF and IP3 require unified signaling")
        n = len(self.program.names)
        transcription = np.full(n, condition.transcription_scale, dtype=float)
        decay = np.ones(n)
        loading = np.full(n, condition.initiation, dtype=float)
        activity = np.ones(n)
        for array, sequence in (
            (transcription, condition.transcription),
            (decay, condition.decay),
            (loading, condition.loading),
            (activity, condition.activity),
        ):
            for gene, v in sequence:
                if gene in self.indices and (array is not activity or self.indices[gene] < self.program.r):
                    array[self.indices[gene]] *= v
                elif gene != "kinase" or array is not activity:
                    raise ValueError(f"{gene} is not a target in this preparation")
        if self.knockout:
            transcription[I[self.knockout]] = 0.0
        if condition.template_activity * self.program.active.max() > 1.0:
            raise ValueError("Activated template fraction exceeds 100%")
        induced = None
        if condition.induction:
            induced = np.zeros(n)
            for gene, target in condition.induction:
                if gene not in self.indices:
                    raise ValueError(f"{gene} is not a target in this preparation")
                j = self.indices[gene]
                induced[j] = transcription[j] * (target - 1.0)
        return Inputs(
            condition,
            transcription,
            decay,
            loading,
            activity,
            dict(condition.activity).get("kinase", 1.0),
            induced,
        )

    def initial(self):
        z = np.zeros(self.size)
        phase = self.program.initial.copy()
        if self.knockout:
            phase[:, I[self.knockout]] = 0.0
        z[self.phase_indices] = phase
        if self.fuel is not None:
            z[FUEL] = self.fuel.initial()
        z[MT] = 1.0
        z[ENERGY] = self.energy.base.initial.vector()
        z[Q] = s.initial(self.profile, self.config.start_fractions, well=self.well)
        z[POS["tgt_u"]] = self.sugar.enzymes.tgt
        if self.immature_index is not None and self.knockout != "QTRT1":
            # The pre-dose reference holds the original chains at balanced
            # replacement, before any loading block. Use the same dilution
            # as Context.tgt. The actual pulse growth and completion rates
            # need not be stationary and take over from t = 0.
            i = I["QTRT1"]
            exit_h = self.program.intrinsic[i] + self.context.growth
            immature = self.config.qtrt_delivery.initial_immature_u(
                self.protein_u[i] * phase[2, i] * exit_h, exit_h
            )
            z[self.immature_index] = immature
            z[POS["tgt_u"]] = self.context.tgt(immature)[2]
        z[POS["surface_slc35f2_u"]] = self.sugar.enzymes.carrier
        z[POS["surface_glut1_u"]] = self.context.amount("SLC2A1", self.frac_glc)
        z[POS["ldha_a4_u"]] = self.context.amount("LDHA", self.frac_a4) / 4.0
        z[POS["population"]] = 1.0
        if self.met is not None:
            z[BIO] = self.met.initial()
            if self.met.path is not None:
                # Treat the FBP coordinate as a hexose-equivalent pool.
                z[ENERGY][7] = self.met.path.equivalent
                z[LOWER] = self.met.path.initial()
        process = self.config.qtrt_rna
        if process is not None:
            selected = self.transit_indices
            target = self.program.messages.birth_h[selected] * phase[0, selected]
            growth = self.context.growth
            if process.start == "regulated":
                # Initialize at the preparation's unperturbed request.
                # Applying a block, induction or change in medium at t=0
                # must not rewrite RNA already in flight. Use requested
                # growth here for steady balance. From the first RHS
                # evaluation dilution follows realized growth.
                baseline = self.controls()
                growth, request, _, _ = self.expression_request(
                    0.0, z, baseline, self.snapshot(z)[2], baseline.condition.glucose_mM
                )
                target = self.program.messages.birth_h[selected] * request[selected]
            self.transit_stocks(z)[:] = process.initial(target, growth)
        if self.coupling is not None:
            self.coupling.initialize(self, z, z[Q])
        return z

    def assembly(self, totals, assembled, growth, immature_qtrt1_u=0.0):
        """Projected SC03 pairing and trafficking in U/h.

        Free subunits are accessible mature chains less bound chains. Each total is translated
        and retired once. Complex loss by the faster subunit leaves the
        other partner in the free fraction of its own total.
        """
        tgt, slc, glut, tetramer = assembled
        first, second = self.qtrt_chains(totals, tgt, immature_qtrt1_u)
        pairing, retirement = self.tgt_rates(first, second, growth)
        d_tgt = pairing - retirement
        surfaces = np.array([slc, glut])
        unexposed = np.maximum(0.0, totals[self.surface_index] - surfaces)
        d_surface = self.delivery * unexposed - (self.k_surface + ENDOCYTOSIS_H + growth) * surfaces
        unpaired = max(0.0, self.a4_eligible * totals[I["LDHA"]] - 4 * tetramer)
        d_a4 = (
            LDHA_MATURATION_H * unpaired / 4.0
            - (self.program.intrinsic[I["LDHA"]] + growth) * tetramer
        )
        return d_tgt, d_surface[0], d_surface[1], d_a4

    def catalytic(self, proteins, totals, assembled, activity, kinase):
        """Available enzymes. No enzyme is consumed by its reaction."""
        tgt, slc, glut, tetramer = assembled
        active = totals * activity
        enzymes = s.Catalysts(
            slc * activity[I["SLC35F2"]],
            tgt * activity[I["QTRT1"]] * activity[I["QTRT2"]],
            active[I["QNG1"]],
            s.KINASE_REF * kinase * proteins[self.indices["unassigned"]],
            active[I["QTMAN"]],
            active[I["QTGAL"]],
        )
        return (
            enzymes,
            glut * activity[I["SLC2A1"]] * self.context.copies_per_u,
            tetramer * activity[I["LDHA"]] * self.context.copies_per_u,
            (active[I["HK1"]] + active[I["HK2"]]) / self.hkr,
            min(proteins[I["PFKP"]] * activity[I["PFKP"]], proteins[I["PKM"]] * activity[I["PKM"]]),
        )

    def expression_request(self, t, x, inputs, energy, mM):
        """Apply growth and nutrient control before routing newly made RNA."""
        c, b = self.context, self.program
        assembled = x[Q.stop : Q.stop + 4]
        pop = x[POS["population"]]
        response = None
        if self.config.adaptation is not None:
            response = stress.respond(self.config.adaptation, x[ADAPTED], energy, self.energy.base)
        rna_supply = inputs.write_rna
        if inputs.induced_delta is not None:
            tau = inputs.condition.induction_h
            induction = (
                hif.state(t, tau)[2] if inputs.condition.hif_driver else -math.expm1(-t / tau)
            )
            rna_supply = rna_supply + induction * inputs.induced_delta
        nutrient = 1.0 if response is None else response.growth_fraction
        if self.config.glucose_support is not None:
            # Actual delivered GLUT1 before transient ATP compensation.
            relative = (
                assembled[2]
                * inputs.activity[I["SLC2A1"]]
                * c.copies_per_u
                / self.energy.base.carbon.glut1_reference
            )
            nutrient = min(nutrient, self.config.glucose_support.fraction(mM, relative))
        requested, transcribe, initiate = regulation.regulate(
            b,
            self.config.growth_limit,
            pop,
            rna_supply,
            inputs.load,
            nutrient,
        )
        return requested, transcribe, initiate, response

    def rhs(self, t, x, inputs, *, expose=False, linear=None):
        c, b = self.context, self.program
        phase, mito, energy, z = self.snapshot(x)
        message, busy, protein = phase
        assembled = x[Q.stop : Q.stop + 4]
        pop = x[POS["population"]]
        cells = self.well.initial_cells * pop
        scale = c.pmol_per_well(1.0, cells)
        mM = inputs.condition.glucose_mM
        if self.config.finite_glucose:
            # 1 mM × 1 mL = 10^6 pmol. Negative net entry returns glucose.
            mM = max(
                0.0,
                mM
                - (x[POS["glucose_net_pmol"]] - inputs.history.glucose)
                / (1.0e6 * self.well.medium_ml),
            )
        fractions = z[5:9] / self.pools
        q_response = (
            self.config.q_respiration.respond(fractions) if self.config.q_respiration else None
        )
        requested, transcribe, initiate, response = self.expression_request(
            t, x, inputs, energy, mM
        )
        speed, request = b.demand(busy, fractions, requested_growth=requested)
        totals = np.maximum(0.0, protein) * self.protein_u
        activity = inputs.activity
        decay = inputs.decay
        oxygen_scale, storage = 1.0, None
        mitochondrial_supply = 1.0
        charging = self.coupling is not None and self.coupling.has_signal
        if self.coupling is not None:
            ready = self.coupling.prepare(x, inputs, totals, transcribe, initiate, requested, mito, energy)
            activity, transcribe, initiate = ready.activity, ready.transcribe, ready.initiate
            decay = ready.decay
            if ready.respiration is not None:
                oxygen_scale = ready.respiration.oxygen_scale
            storage = ready.storage
            if charging:
                # Mitochondrial translation shares the energy supply but
                # uses its own ribosomes, factors and tRNAs.
                mt_request = b.mt_residues * (b.mt.intrinsic + requested) / 3600.0
                mitochondrial_supply = amino.precursor_saturation(
                    *(np.maximum(x[FUEL][:2], 0.) / self.fuel.vol)
                ) * ready.mt_translation.supply_relative
                ready.termination = self.coupling.recycle.termination_scale(
                    (speed @ b.budget_h) * ready.speed, active_u=ready.active,
                    gtp_mM=x[self.coupling.purines][3] / c.cytosol_pl,
                )
                ready.speed *= ready.termination
                request = mt_request * mitochondrial_supply + (request - mt_request) * ready.speed
                speed = speed * ready.speed
        enzymes, glut, ldha, hk, gly = self.catalytic(
            np.maximum(protein, 0.0),
            totals,
            np.maximum(assembled, 0.0),
            activity,
            inputs.kinase,
        )
        hk_limit = None
        if response is not None:
            glut *= response.transport
            hk_limit = stress.hk_ceiling(hk)
            hk *= response.hexokinase
        raw = en.channel_energy_fluxes(
            energy, self.energy, mM, glut, ldha, inputs.condition.oxygen_mM, request
        )
        if self.config.glucose_carrier is not None:
            inward, outward = self.config.glucose_carrier.flux(self.energy.base, energy, mM, glut)
            raw = replace(raw, base=replace(raw.base, glucose_in=inward, glucose_out=outward))
        if response is not None:
            raw = stress.update(raw, response)
        # Scale the two *existing* rates, before updating any ATP or
        # carbon pool. Equal turnover of HK1 and HK2, and the smaller
        # relative PFKP/PKM abundance as a bottleneck, are hypotheses.
        f = replace(
            raw.base,
            glucose_phosphorylation=raw.base.glucose_phosphorylation * hk,
            glycolysis=raw.base.glycolysis * gly,
        )
        ef = en.ChannelEnergyFluxes(f, raw.matrix_hk_atp * hk)
        revised = supply = None
        if self.fuel is not None:
            outside = inputs.condition.glutamine_mM
            if self.fuel.p.finite:
                uptake = x[FUEL][amino.J["glutamine_in_pmol"]] - inputs.history.glutamine
                outside = max(0.0, outside - uptake / (1.0e6 * self.well.medium_ml))
            supply = self.fuel.offer(
                x[FUEL],
                outside,
                np.maximum(protein, 0.0),
                max(0.0, mito),
                activity,
                energy,
                raw.base,
                charged=charging,
                gradients=ready.gradients if charging else None,
            )
            if self.coupling is not None and ready.respiration is not None:
                # Replace the single alpha-subunit proxy at its only use.
                supply = replace(supply, synthesis=ready.respiration.synthase_scale)
        if self.met is not None:
            bl = inputs.condition.lactate_mM
            bp = inputs.condition.pyruvate_mM
            if self.config.finite_organic_acids:
                denom = 1.0e6 * self.well.medium_ml
                bl = max(0.0, bl + (x[POS["lactate_out_pmol"]] - inputs.history.lactate) / denom)
                bp = max(
                    0.0, bp + (x[BIO][met.J["pyruvate_out_pmol"]] - inputs.history.pyruvate) / denom
                )
            revised = self.met.rates(
                x[BIO],
                energy,
                raw,
                np.maximum(0.0, protein),
                activity,
                max(0.0, assembled[3]) * c.copies_per_u,
                hk,
                inputs.condition.oxygen_mM,
                bl,
                bp,
                x[LOWER],
                supply,
                hk_limit,
                self.config.adaptation.leak if response is not None else 0.0,
                q_response,
                oxygen_scale,
                storage,
                self.coupling.nad_adjust(x) if charging else 0.,
            )
            ef = revised.channel
            f = ef.base
        allocation = None
        if inputs.resources is not None:
            if supply is None or revised is None:
                raise ValueError("Resource allocation needs the shared fuel and carbon equations")
            # After the shared oxygen allocation, before ANY derivative.
            # Replace rates in place in the calculation, never in the state.
            allocation = inputs.resources.allocate(
                cell=self, time_h=t, state=x, inputs=inputs, cells=cells,
                speed=speed, requested_growth=requested, demand_s=request,
                transcribe=transcribe, supply=supply, metabolism=revised,
            )
            revised, supply = allocation.metabolism, allocation.supply
            ef = revised.channel
            f, transcribe = ef.base, allocation.transcribe
        availability = f.residues_s / request if request > 0.0 else 0.0
        transit = self.config.qtrt_rna
        if transit is not None:
            # Regulated transcription drives new nuclear entry. The only
            # input to the two existing cytosolic template equations is
            # export from the current transit states. Never add both.
            stages = self.transit_stocks(x)
            selected = self.transit_indices
            reference = b.messages.birth_h[selected]
            requested_rna_h = reference * transcribe[selected]
            transcribe = transcribe.copy()
            transcribe[selected] = transit.arrival(stages) / reference
        expr = b.flux(
            phase,
            mito,
            speed,
            availability,
            transcribe,
            initiate,
            requested_growth=requested,
            active_scale=inputs.condition.template_activity,
            decay=decay,
            mitochondrial_supply=mitochondrial_supply,
            intrinsic=ready.intrinsic if charging else None,
            particles=ready.particles if charging else None,
            recycling=ready.held if charging else 0.,
            growth_ceiling=None if allocation is None else allocation.growth_ceiling,
            extra_retirement=getattr(allocation, "extra_retirement", None),
        )
        growth = expr.growth
        if linear is not None:
            # Per-cohort rates for the sparse Newton matrix. Use the
            # one-sided runoff slope even when a cohort is currently empty.
            unit_speed, _ = b.demand(np.ones_like(busy), fractions, requested_growth=requested)
            linear.update(growth=growth, free=expr.free, complete=expr.complete_h,
                          totals=totals, speed=unit_speed * ready.speed * availability,
                          initiate=initiate, decay=decay, ready=ready)
        transit_flux = (
            transit.flux(stages, requested_rna_h, growth) if transit is not None else None
        )
        # One chain enters Program.flux's total. Only its competence changes
        # here. QTRT2 remains available immediately on chain completion.
        immature = self.immature_qtrt1(x)
        i = I["QTRT1"]
        delivery = self.config.qtrt_delivery.flux(
            immature, expr.complete_h[i] / c.copies_per_u, b.intrinsic[i] + growth
        )
        tc = max(0.0, energy.cyt_atp)
        # No Q-kinase K_ATP known. Borrow the normalized cytosolic ATP
        # saturation used for translation and HK in this same preparation.
        kp = min(1.0, tc / (self.half_atp + tc) * (self.half_atp + self.atp0) / self.atp0)
        dz = self.sugar.rates(z, enzymes, growth, scale, kp)
        kinase_cost = dz[s.INDEX["ATP_to_ADP_pmol"]] * 1000.0 / cells
        coupled = None
        if self.coupling is not None:
            coupled = self.coupling.finish(
                x, ready, expr, energy, x[FUEL], supply, revised, z, dz,
                scale, self.config.survival.hazard(x[ADAPTED]) if self.config.survival else 0.0,
                expose=expose, transit=transit_flux, glucose6p=x[BIO][0], cells=cells, mito=mito,
            )
            supply = coupled.supply
        if expose:
            return Rates(
                expr,
                ef,
                mM,
                enzymes,
                kinase_cost,
                availability,
                b.occupied * busy,
                tuple(assembled),
                fractions,
                revised,
                supply,
                requested,
                transcribe,
                response,
                q_response,
                delivery,
                dz[s.INDEX["released_guanine_pmol"]],
                transit_flux,
                coupled.readouts if coupled else None,
                decay,
                allocation,
            )
        if revised is None:
            de = 3600.0 * np.asarray(en.channel_energy_derivative(energy, ef))
            dbio = np.zeros(len(met.STATE))
            exported = f.lactate
            net_atp = f.glycolytic_atp_net
        else:
            de, dbio = met.derivative(
                energy, x[BIO], revised, growth, cells,
                pgm_to_g6p_h=coupled.pgm if coupled else None,
                nadh_input_h=coupled.nadh if coupled else 0.0,
            )
            exported = revised.lactate_export
            net_atp = revised.net_atp
        # One ATP per phosphorylated Q, credited as ADP exactly once.
        de[0] -= kinase_cost
        de[1] += kinase_cost
        if coupled is not None:
            de[:6] += coupled.adenylates
            de[6] += coupled.glucose
            de[7] += 0.5 * coupled.triose
        # Per-cell adenylates and the endogenous reserve are reference pools.
        # Effective synthesis of new-pool material offsets dilution. The
        # background energy charge of this synthesis is in other demand.
        # Track dilution of free carbon explicitly, including its cost to
        # the extracellular medium when the population expands.
        de[6:9] -= growth * x[ENERGY][6:9]
        # The post-calibration reporter retains the old G-only rate. It
        # does not synthesize a second protein or consume an extra ribosome.
        share = self.hn_share
        full = 1.0 + (RATE_RATIO - 1.0) * fractions[:2]
        hn_rate = 0.5 * np.sum(self.pools[:2] * full / ((1.0 - share) * full + share))
        new_ready = (0.5 - x[POS["adjusted_ready_u"]]) * hn_rate
        du = self.assembly(totals, assembled, growth, immature)
        if coupled is not None and coupled.surface is not None:
            du = du[0], du[1] + coupled.surface[0], du[2] + coupled.surface[1], du[3]
        if self.config.q_redistribution is not None:
            removal = self.config.q_redistribution.internalize(assembled[1], z, self.well.medium_ml)
            du = (du[0], du[1] - removal, du[2], du[3])
        out = np.empty(self.size if allocation is None else len(x))
        if coupled is not None:
            out[self.coupling.span] = coupled.changes
        if self.immature_index is not None:
            out[self.immature_index] = delivery.immature_u_h
        if transit_flux is not None:
            out[self.transit_slice] = transit_flux.dstate_copies_h.ravel()
        if response is not None:
            out[ADAPTED] = response.change_h
        out[self.phase_indices] = expr.template, expr.engaged, expr.protein
        if supply is not None:
            out[FUEL] = amino.derivative(x[FUEL], supply, revised.amino_acid, cells, growth)
        out[MT] = expr.mitochondrial
        out[ENERGY] = de
        out[Q] = dz
        factor = 3.6 * cells  # fmol/cell/s to pmol/well/h
        carbon = _carbon(energy) + met.carbon(x[BIO]) + x[LOWER].sum()
        if self.coupling is not None:
            carbon += self.coupling.carbon(x, z)
        out[BIO] = dbio
        out[LOWER] = (
            lower.derivative(x[LOWER], revised.lower_path, growth)
            if revised is not None and revised.lower_path is not None
            else 0.0
        )
        out[Q.stop : BIO.start] = (
            *du,
            growth * pop,
            new_ready,
            (f.glucose_in - f.glucose_out) * factor,
            exported * factor,
            f.pyruvate_biosynthesis * factor,
            f.oxygen_from_glucose * factor,
            f.oxygen_from_reserve * factor,
            growth * carbon * cells / 1000.0,
            3600.0 * net_atp,
            3600.0 * f.mitochondrial_atp,
            3600.0 * 4 * f.residues_s / en.MOLECULES_PER_FMOL,
            3600.0 * (f.other_cyt_atp_to_adp + f.matrix_atp_to_adp),
            kinase_cost,
            expr.produced_pg_h * pop,
            expr.degraded_pg_h * pop,
            expr.residues_s * 3600.0,
            pop,
            availability,
        )
        if self.config.survival is not None:
            # Birth still dilutes intracellular stocks at gross growth.
            loss = self.config.survival
            out[POS["population"]] -= pop * loss.hazard(x[ADAPTED])
            out[MORTALITY] = loss.derivative(
                x[MORTALITY],
                x[ADAPTED],
                growth,
                pop,
                cells,
                expr.mass_pg,
                sum(z[2:9]) * scale,
                carbon,
                x[FUEL],
            )
        if allocation is not None:
            out[self.size:] = allocation.derivative(expr)
        return out

    def observe(self, t, x, inputs, *, genes=None):
        phase, mt, energy, z = self.snapshot(x)
        roles = self.rhs(t, x, inputs, expose=True)
        expr, f = roles.expression, roles.energy.base
        pop = x[POS["population"]]
        cells = self.well.initial_cells * pop
        scale = self.context.pmol_per_well(1.0, cells)
        amount = s.observe(
            z, scale, self.profile, self.q_total + inputs.history.extra_q + inputs.history.extra_Q
        )
        a = {key: x[i] for key, i in POS.items()}
        t0 = self.energy.base.initial
        e = np.asarray(energy.vector())
        e0 = np.asarray(t0.vector())
        adenine = e[:6].sum()
        adenine_error = adenine - e0[:6].sum()
        sensors = en.sensor_readouts(energy, self.energy.base)
        # Check whole-well carbon independently against cumulative fluxes.
        # Loss of per-cell intermediates to growth is already included in
        # total cells × stock. It must not be added back as an output.
        carbon = (
            2 * a["glucose_net_pmol"]
            - a["lactate_out_pmol"]
            - a["other_pyruvate_pmol"]
            - a["glucose_oxygen_pmol"] / 3.0
            - (cells * _carbon(energy) - self.well.initial_cells * _carbon(t0)) / 1000.0
        )
        bio = roles.metabolism
        extra = {}
        if bio is not None:
            z0 = self.start[BIO]
            m = x[BIO]
            extra = dict(zip(met.STATE, m, strict=True))
            # The old lump spent three O2 per pyruvate. Resolve pyruvate
            # oxidation and redox shuttling separately, then include both
            # additional medium exchanges and the new stores.
            carbon += (
                a["glucose_oxygen_pmol"] / 3.0
                - extra["oxidized_pyruvate_pmol"]
                - extra["pyruvate_out_pmol"]
                - (cells * met.carbon(m) - self.well.initial_cells * met.carbon(z0)) / 1000.0
            )
            g_balance = (
                z0[1]
                + extra["glycogen_deposited_fmol"]
                - extra["glycogen_released_fmol"]
                - extra["glycogen_diluted_fmol"]
                - m[1]
            )
            h_balance = (
                z0[3]
                + extra["formed_nadh_fmol"]
                - extra["ldh_net_fmol"]
                - extra["shuttled_nadh_fmol"]
                - extra["diluted_nadh_fmol"]
                - m[3]
            )
            extra.update(
                glycogen_pg=m[1] * met.RESIDUE_PG,
                nad_uM=bio.nad,
                nadh_uM=bio.nadh,
                redox_ratio=bio.nadh / bio.nad if bio.nad > 0.0 else None,
                medium_lactate_mM=bio.external_lactate,
                medium_pyruvate_mM=bio.external_pyruvate,
                glycolysis_fmol_h=3600.0 * f.glycolysis,
                ldha_net_fmol_h=3600.0 * bio.ldha,
                ldhb_net_fmol_h=3600.0 * bio.ldhb,
                shuttle_nadh_fmol_h=3600.0 * bio.shuttle,
                pyruvate_out_fmol_h=3600.0 * bio.pyruvate_export,
                oxidized_pyruvate_fmol_h=3600.0 * bio.pyruvate_oxidation,
                HK_fmol_h=3600.0 * f.glucose_phosphorylation,
                PFK_fmol_h=3600.0 * bio.pfk,
                glycogen_form_fmol_h=3600.0 * bio.store,
                glycogen_use_fmol_h=3600.0 * bio.release,
                glycogen_error_fmol=g_balance,
                nadh_error_fmol=h_balance,
                min_metabolites_fmol=min(*m[:4], self.met.total_nad - m[3] + (
                    self.coupling.nad_adjust(x) if self.coupling and self.coupling.has_signal else 0.
                )),
            )
        if bio is not None and bio.lower_path is not None:
            # e7 includes the rapidly equilibrating triose pool in units
            # of hexose. It is already accounted in the terminal stock.
            path = self.met.path
            carbon += (
                self.well.initial_cells * (path.triose + self.start[LOWER].sum())
                - cells * x[LOWER].sum()
            ) / 1000.0
            forms = path.speciate(energy, x[LOWER])
            extra.update(
                **{name + "_fmol": v for name, v in vars(forms).items()},
                GAPDH_fmol_h=3600.0 * bio.lower_path.gap,
                PGK_fmol_h=3600.0 * bio.lower_path.pgk,
                PK_fmol_h=3600.0 * bio.lower_path.pk,
            )
            extra["min_metabolites_fmol"] = min(extra["min_metabolites_fmol"], *x[LOWER])
        if roles.supply is not None:
            extra.update(
                amino.observe(
                    self.fuel, x[FUEL], roles.supply, bio.amino_acid, cells, self.well.initial_cells
                )
            )
            extra["min_metabolites_fmol"] = min(extra["min_metabolites_fmol"], *x[FUEL][:2])
        if roles.q_response is not None:
            h = roles.q_response
            extra.update(
                q_response_unmarked=h.unmarked,
                q_residual_fraction=h.residual_fraction,
                q_respiratory_scale=h.respiratory_scale,
                q_yield_ATP_per_O2=h.ATP_per_O2,
            )
        if roles.response is not None or roles.q_response is not None:
            y0 = (
                roles.q_response.ATP_per_O2
                if roles.q_response
                else self.config.energy.atp_per_oxygen
            )
            extra["additional_uncoupled_oxygen_fmol_h"] = 3600 * (
                f.oxygen - f.mitochondrial_atp / y0
            )
        if roles.response is not None:
            extra.update(
                adapted=x[ADAPTED],
                glycolytic_transport=roles.response.transport,
                HK_recruitment=roles.response.hexokinase,
                background_request=roles.response.background_fraction,
            )
        charge = (
            a["glycolytic_atp_fmol"]
            + a["oxidative_atp_fmol"]
            - a["translation_atp_fmol"]
            - a["other_atp_fmol"]
            - a["salvage_atp_fmol"]
            - _currency(energy)
            + _currency(t0)
        )
        if roles.unified is not None:
            extra.update(roles.unified)
            charge -= roles.unified.get("extra_atp_eq_fmol", 0.0)
            adenine_error += roles.unified.get("adenine_outside_energy_fmol", 0.0)
            carbon -= roles.unified.get("pentose_to_ribose_and_co2_pmol", 0.0)
            carbon -= roles.unified.get("hexose_to_hbp_triose_equivalents_pmol", 0.0)
            if "glutamate_to_gsh_pmol" in roles.unified:
                extra["glutamate_export_pmol"] = extra["glutamate_loss_pmol"] - extra["glutamate_to_gsh_pmol"]
                extra["glutamine_error_pmol"] += extra["glul_recovered_pmol"]
                extra["nitrogen_error_pmol"] += extra["cda_nitrogen_pmol"] - extra["ammonium_retained_pmol"]
            carbon += (
                self.well.initial_cells * self.coupling.carbon(self.start, self.start[Q])
                - cells * self.coupling.carbon(x, z)
            ) / 1000.0
        protein = (
            self.net_protein0 + a["new_protein_pg"] - a["lost_protein_pg"] - expr.mass_pg * pop
        )
        if self.config.survival is not None:
            extra.update(
                self.config.survival.observe(
                    x[MORTALITY], x[ADAPTED], pop, expr.growth, self.well.initial_cells
                )
            )
            amount["well_error_pmol"] += extra["removed_q_pmol"]
            protein -= extra["removed_protein_pg_per_seed"]
            carbon -= extra["removed_carbon_pmol"]
            q, g = extra["removed_gln_pmol"], extra["removed_glu_pmol"]
            extra["glutamine_error_pmol"] -= q
            extra["gln_carbon_error_pmol"] -= 5 * (q + g)
            extra["nitrogen_error_pmol"] -= 2 * q + g
        first, second = self.qtrt_chains(
            phase[2] * self.protein_u, a["tgt_u"], self.immature_qtrt1(x)
        )
        qtrt_free = first.raw_free_u, second.raw_free_u
        pairing, retirement = self.tgt_rates(first, second, expr.growth)
        unassembled = (
            self.protein_u[I["LDHA"]] * phase[2, I["LDHA"]] * self.a4_eligible - 4 * a["ldha_a4_u"]
        )
        inactive_surface = self.protein_u[self.surface_index] * phase[
            2, self.surface_index
        ] - np.asarray([a["surface_slc35f2_u"], a["surface_glut1_u"]])
        # Transient runoff after loss of still-loaded messages can leave
        # no meaningful stationary polysome mapping.
        active = inputs.condition.template_activity
        possible = self.program.capacity * phase[0] * active
        overpacked = np.maximum(0.0, roles.ribosomes - possible).sum()
        if active > 0.0 and expr.total > 0.0 and overpacked < 1e-6:
            polysomes = polysomal_fraction(self.program, *phase, active, particles=expr.total)
        else:
            polysomes = None
        messages = self.program.messages
        rna = messages.rates(phase[0], expr.growth, roles.transcription, roles.decay)
        _, accessible = messages.counts(phase[0], inputs.condition.template_activity)
        results = dict(
            time_h=t,
            mRNA_copies=phase[0] @ messages.copies,
            mRNA_accessible=accessible.sum(),
            mRNA_synthesis_h=rna.synthesis_h.sum(),
            mRNA_degradation_h=rna.degradation_h.sum(),
            mRNA_dilution_h=rna.dilution_h.sum(),
            mRNA_change_h=expr.template @ messages.copies,
            cells=cells,
            glucose_mM=roles.glucose_mM,
            extra_q_pmol=inputs.history.extra_q,
            extra_Q_pmol=inputs.history.extra_Q,
            growth_h=expr.growth,
            requested_growth_h=roles.requested_growth,
            protein_pg=expr.mass_pg,
            relative_protein_biomass=expr.mass_pg * pop / self.net_protein0,
            synthesis_pg_h=expr.produced_pg_h,
            degradation_pg_h=expr.degraded_pg_h,
            ribosomes=expr.total,
            free_ribosomes=expr.free,
            engaged_ribosomes=roles.ribosomes.sum(),
            polysomes=polysomes,
            runoff_excess=overpacked,
            translation_aa_s=expr.residues_s,
            ATP_availability=roles.available,
            translation_atp_eq_s=4.0 * expr.residues_s,
            kinase_fmol_h=roles.kinase_fmol_h,
            cyt_atp_fmol=energy.cyt_atp,
            cyt_adp_fmol=energy.cyt_adp,
            cyt_amp_fmol=energy.cyt_amp,
            matrix_atp_fmol=energy.matrix_atp,
            matrix_adp_fmol=energy.matrix_adp,
            matrix_amp_fmol=energy.matrix_amp,
            energy_charge=_currency(energy) / (2 * adenine),
            free_glucose_fmol=energy.free_glucose,
            phosphorylated_glucose_fmol=energy.phosphorylated_glucose,
            pyruvate_fmol=energy.pyruvate,
            respiratory_reserve_fmol=energy.reserve_oxygen_equivalent,
            glucose_in_fmol_h=3600.0 * (f.glucose_in - f.glucose_out),
            glucose_inward_fmol_h=3600.0 * f.glucose_in,
            glucose_outward_fmol_h=3600.0 * f.glucose_out,
            lactate_out_fmol_h=3600.0 * (bio.lactate_export if bio else f.lactate),
            oxygen_fmol_h=3600.0 * f.oxygen,
            net_glycolytic_atp_fmol_h=3600.0 * (bio.net_atp if bio else f.glycolytic_atp_net),
            oxidative_atp_fmol_h=3600.0 * f.mitochondrial_atp,
            matrix_sensor=sensors[0],
            glucose_sensor=sensors[1],
            free_qtrt1_u=qtrt_free[0],
            free_qtrt2_u=qtrt_free[1],
            immature_qtrt1_u=first.immature_u,
            inaccessible_qtrt1_u=first.inaccessible_u,
            inaccessible_qtrt2_u=second.inaccessible_u,
            QTRT1_ready_u_h=roles.qtrt1_delivery.ready_u_h,
            QTRT2_ready_u_h=expr.complete_h[I["QTRT2"]] / self.context.copies_per_u,
            QTRT1_starts_h=expr.starts_h[I["QTRT1"]],
            QTRT2_starts_h=expr.starts_h[I["QTRT2"]],
            tgt_pairing_u_h=pairing,
            tgt_loss_u_h=retirement,
            catalytic_tgt_u=roles.enzyme.tgt,
            exchange_pmol_h=roles.exchange_pmol_h,
            exchange_u_h=roles.exchange_pmol_h / scale,
            active_qng1_u=roles.enzyme.qng1,
            ldha_a4_precursor_u=unassembled,
            adenine_error_fmol=adenine_error,
            energy_error_fmol=charge,
            translation_error_fmol=a["translation_atp_fmol"]
            - 4.0 * a["formed_residues"] / en.MOLECULES_PER_FMOL,
            carbon_error_pmol=carbon,
            protein_error_pg=protein,
            ribosome_error=expr.total - expr.free - roles.ribosomes.sum() - extra.get("recycling_held_copies", 0.),
            min_energy_fmol=e.min(),
            min_protein_u=min(
                *qtrt_free,
                unassembled,
                *inactive_surface,
                *roles.assembled,
                np.min(phase[2] * self.protein_u),
            ),
            min_expression_scale=min(np.min(phase), mt),
            **a,
            **amount,
            **extra,
        )
        for gene in self.program.genes if genes is None else genes:
            i = self.indices[gene]
            results[gene + "_mrna"] = self.program.templates[i] * phase[0, i]
            results[gene + "_mrna_synthesis_h"] = rna.synthesis_h[i]
            results[gene + "_mrna_degradation_h"] = rna.degradation_h[i]
            results[gene + "_ribosomes"] = roles.ribosomes[i]
            results[gene + "_chains"] = self.program.chains[i] * phase[2, i]
            results[gene + "_chains_h"] = expr.complete_h[i]
        if roles.transit is not None:
            # mRNA_synthesis_h already reports arrival into the usable
            # pool. These recruitment and in-flight amounts are upstream.
            transit = roles.transit
            stages = self.transit_stocks(x)
            for j, gene in enumerate(QTRT_GENES):
                results[gene + "_recruited_h"] = transit.recruited_copies_h[j]
                results[gene + "_in_flight"] = stages[j].sum()
                results[gene + "_transit_dilution_h"] = transit.dilution_copies_h[j]
                results[gene + "_transit_change_h"] = transit.dstate_copies_h[j].sum()
                for name, value in zip(self.config.qtrt_rna.stages, stages[j], strict=True):
                    results[gene + "_" + name + "_copies"] = value
        return results

    def integrate(
        self,
        hours,
        condition=Condition(),
        *,
        start=None,
        t0=0.0,
        method="BDF",
        rtol=2e-7,
        atol=None,
        history=MediumHistory(),
        sparse=None,
    ):
        """Integrate one interval, keeping concentration and extensive states together.

        Pass a scalar or packed-state vector for a study with explicit
        absolute tolerances. The original default applies otherwise.
        """
        times = np.asarray(hours, dtype=float)
        if (
            times.ndim != 1
            or not len(times)
            or times[0] < t0
            or times[-1] <= t0
            or np.any(np.diff(times) <= 0)
            or not np.isfinite(times).all()
        ):
            raise ValueError("Use a positive duration and a strictly increasing time grid")
        u = replace(self.controls(condition), history=history)
        x0 = self.start if start is None else np.asarray(start)
        if x0.shape != (self.size,) or not np.isfinite(x0).all():
            raise ValueError("Incompatible start")
        calls = 0
        def evaluate(t, x, u, *, linear=None):
            nonlocal calls
            calls += 1
            return self.rhs(t, x, u, linear=linear)

        begin = perf_counter()
        if sparse is None:
            sparse = self.coupling is not None and self.size > 450 and method == "BDF"
        transform = None
        options = {}
        if sparse:
            if self.coupling is None or method != "BDF":
                raise ValueError("The sparse formulation requires a unified cell and BDF")
            from .stiff import Sparse

            transform = Sparse(self, evaluate)
            options["jac"] = transform.jac
        sol = solve_ivp(
            transform.fun if transform else evaluate,
            (t0, times[-1]),
            transform.pack(x0) if transform else x0,
            method=method,
            args=(u,),
            t_eval=times,
            rtol=rtol,
            atol=rtol * 1e-3 if atol is None else atol,
            **options,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        if transform:
            sol.y = transform.unpack(sol.y)
        if times[0] == t0:
            # SciPy can reconstruct the first requested sample from its
            # interpolant. Report the known boundary exactly, including
            # sub-resolution values left by the preceding integration.
            sol.y[:, 0] = x0
        result = Trace(self, sol.t, sol.y.T, u, sol.nfev, calls, sol.njev, sol.nlu, perf_counter() - begin)
        if (listener := _trace_listener.get()) is not None:
            listener(result)
        return result


@dataclass(frozen=True)
class Trace:
    cell: Cell
    times: np.ndarray
    states: np.ndarray
    inputs: Inputs
    evaluations: int
    rhs_calls: int = 0
    jacobians: int = 0
    factorizations: int = 0
    seconds: float = 0.0

    def rows(self, *, genes=None):
        """Return the assay panel plus targeted cohorts, or an explicit selection.

        Use genes=cell.program.genes for the wide table of every promoted
        transcript and protein. The default stays compact in large cells.
        """
        if genes is None and self.cell.coupling is not None:
            selected = set((*met.GENES, *amino.NEW, "ASNS", "ATF4", "NARS1", "GALE",
                            "TFRC", "FTH1", "JUNB", "DUSP1", "NXF1", "ACTB",
                            "JUN", "FOS", "CCND1", "EGFR", "GCLC", "HSPA8", "NAMPT"))
            u = self.inputs.condition
            for group in (u.transcription, u.decay, u.loading, u.activity, u.induction):
                selected.update(g for g, _ in group)
            genes = tuple(g for g in self.cell.program.genes if g in selected)
        return [
            self.cell.observe(float(t), x, self.inputs, genes=genes)
            for t, x in zip(self.times, self.states, strict=True)
        ]

    def amounts(self, index=-1):
        """SC03 amounts in this scenario's U. Load the selected inventory lazily."""
        from .stock_map import amounts

        return amounts(self.cell, self.states[index], time=self.times[index], inputs=self.inputs)

    def continue_with(
        self, hours, condition=None, *, renew_carbon=False, add_q_nM=0.0, add_Q_nM=0.0,
        add_holo_nM=0.0, wash_tf=False, add_zinc_nM=0.0, **solver
    ):
        """Continue the same culture with an optional carbon exchange or spike.

        renew_carbon resets extracellular glucose, lactate, pyruvate and
        glutamine to the input concentrations and clears bath ammonium.
        A transferrin wash replaces extracellular Tf and the background
        Fe, Zn, Ca, Na and K baths. Both exchanges leave the tracked
        q/Q bath alone. Spikes increase the q/Q concentrations by
        the specified doses with negligible volume change. All integrated
        medium exchanges remain cumulative from the original inoculum.
        """
        if not all(math.isfinite(v) and v >= 0 for v in (add_q_nM, add_Q_nM)):
            raise ValueError("Supply a finite nonnegative q or Q dose")
        x = self.states[-1].copy()
        if add_holo_nM or add_zinc_nM or wash_tf:
            if self.cell.coupling is None or not self.cell.coupling.has_iron:
                raise ValueError("Transferrin feeding requires the iron route")
            self.cell.coupling.feed(x, add_holo_nM, wash_tf, add_zinc_nM)
        h = self.inputs.history
        if renew_carbon:
            h = replace(
                h,
                glucose=x[POS["glucose_net_pmol"]],
                lactate=x[POS["lactate_out_pmol"]],
                pyruvate=x[BIO][met.J["pyruvate_out_pmol"]],
                glutamine=x[FUEL][amino.J["glutamine_in_pmol"]] if self.cell.fuel else 0.0,
                ammonium=x[FUEL][amino.J["ammonium_pmol"]] if self.cell.fuel else 0.0,
            )
        additions = np.array((add_q_nM, add_Q_nM)) * self.cell.well.medium_ml
        x[Q][:2] += additions
        h = replace(h, extra_q=h.extra_q + additions[0], extra_Q=h.extra_Q + additions[1])
        return self.cell.integrate(
            hours,
            condition or self.inputs.condition,
            start=x,
            t0=float(self.times[-1]),
            history=h,
            **solver,
        )
