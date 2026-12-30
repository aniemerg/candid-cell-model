"""TFRC delivery, iron uptake and ferritin storage on the HeLa clock.

Intracellular amounts are in HeLa U per reference cell (0.94 amol at the
default cytosol volume). Bath amounts and exchanges are in pmol per well.
Iron stocks count elemental Fe, and ligand stocks count transferrin molecules.
Expression owns total TFRC, LZTFL1, FTH1 and FTL. The amounts tracked here
partition those totals or describe their ligand and chemical products.
"""

from dataclasses import dataclass
import math

import numpy as np

from . import matrix_iron as matrix


GENES = (
    ("TFRC", "P02786"),
    ("LZTFL1", "Q9NQ48"),
    ("FTH1", "P02794"),
    ("FTL", "P02792"),
)
REDUCTION = (("STEAP3", "Q658P3"), ("SLC11A2", "P49281"))

FE_PER_HOLO = 2.0
# Entry-revision WT fit to Promchan and Natarajan HeLa Fig. 6/7 (pilot
# frozen/parameters.json), per minute multiplied by 60. These poorly
# constrained effective rates carry the pilot's context dependence.
ENTRY_H = 60.0 * 0.14649026648240324
SORTING_EXIT_H = 60.0 * 0.10992400348461007
# CPX-26673 describes a 24-mer with variable H:L. Choose an assumed H-rich
# 18:6 mixed cage near the HeLa chain ratio in frozen/abundance/copies.csv.gz.
# Excess unpaired chains remain in the expression totals.
H_PER_CAGE, L_PER_CAGE = 18, 6
STAGES = (
    "holo_pmol",
    "apo_pmol",
    "immature_u",
    "bound_u",
    "sorting_u",
    "waiting_u",
    "adaptor_loaded_u",
    "labile_iron_u",
    "ferritin_iron_u",
    "holo_added_pmol",
    "holo_washed_pmol",
    "apo_washed_pmol",
    "lost_ligand_pmol",
    "lost_iron_pmol",
    "delivered_iron_pmol",
    "acidifying_u",
    "ferric_u",
    "ferrous_u",
    "entered_iron_pmol",
)
INDEX = {name: i for i, name in enumerate(STAGES)}


def ferritin_cages_u(totals_u):
    return min(totals_u["FTH1"] / H_PER_CAGE, totals_u["FTL"] / L_PER_CAGE)


@dataclass(frozen=True)
class TransferrinFlux:
    dstate_h: np.ndarray
    readouts: dict[str, float]


@dataclass(frozen=True)
class Transferrin:
    """Diferric transferrin pulse and wash with finite ligand and adaptor."""

    # Fig. 7D (doi:10.1371/journal.pone.0226298) used 25 µg/mL Tfn-568
    # in HeLa, approximately 312.5 nM at an assumed 80 kDa. Specify holo
    # independently since the labeled transferrin's loading need not match.
    initial_holo_nM: float = 0.0
    chemistry: bool = True
    matrix_iron: matrix.MatrixIron | None = None

    # Borrow a 30-min maturation half-time from the time to acquire Endo H
    # resistance in HepG2 (PMCID PMC2116245, Fig. 3A). The effective step
    # also absorbs later delivery and dimerization, unmeasured here.
    maturation_h: float = 2.0 * math.log(2.0)
    initial_immature_fraction: float = 0.04  # assumed near balanced replacement

    # HeLa pilot regression used an assumed 1/min binding hazard at the
    # assay dose. Convert 60/h / 312.5 nM to a bimolecular coefficient.
    binding_per_nM_h: float = 0.192
    # Measured 27 nM K_D for reversible diferric binding to HeLa, PMID
    # 6286649. The implied k_off = K_D k_on borrows the effective k_on above.
    binding_kd_nM: float = 27.0
    entry_h: float = ENTRY_H
    sorting_exit_h: float = SORTING_EXIT_H
    # Assume one minute of the pilot's sorting residence corresponds
    # to endosomal acidification and release (PMC3156180, PMC2933096).
    # This is a lumped in-cell delay, not the purified lobe rate.
    acid_release_h: float = 60.
    # l11_steap3 and l11_dmt1_manganese. Assume one quarter of each
    # delivered chain is endosomal and the lumen is 1% of cytosolic
    # water. At apparent saturation choose one pair reduced per s
    # per STEAP3 and one ferrous ion exported per s per DMT1.
    endosomal_fraction: float = .25
    lumen_volume_ratio: float = .01
    reduction_pairs_s: float = 1.
    ferrous_transport_s: float = 1.
    slow_fraction: float = 0.5  # assumed share routed from sorting to ERC
    # Native pilot: RAB15-dependent return 0.5 * 0.2 of total sort exit at
    # reference adaptor availability. Fold the Rab15–REP15 capacity and
    # reactivation into this hazard. CRMP2 restraint is omitted here.
    rab_return_h: float = 0.1 * SORTING_EXIT_H
    # Native pilot: remaining 0.5 * 0.8 of the sorting exit at reference
    # free adaptor. Divide by 0.164 U, the HeLa total from 93,056 LZTFL1
    # chains at 0.94 pL. All chains are potentially accessible on this
    # scale. AP-1A availability and pairing are absorbed in capture.
    adaptor_capture_per_u_h: float = 0.4 * SORTING_EXIT_H / 0.164
    # Explicit loaded leg from l12_lztfl1_tfrc, 0.5/T at T = 10 min.
    adaptor_release_h: float = 3.0

    # Borrow 0.5 µM from the upper K562 calcein estimate (PMC7497409, ref.
    # 5). HeLa calcein responds to accessible cytosolic iron (PMC1874234),
    # and this starting amount is an illustrative estimate for HeLa.
    initial_labile_u: float = 0.5
    initial_ferritin_fill: float = 0.0  # begin with capacity for new tracer iron
    # l01_iron's single two-Fe tracer event is an oxidation increment.
    # H-rich ferritin can accumulate many increments. Use 1,000 Fe per
    # cage as an effective storage window (PMC5938754, human recombinant
    # heteropolymers and tissue data, PMC3924584). This is a scenario
    # estimate for available capacity, not a HeLa saturation measurement.
    ferritin_capacity_fe: float = 1000.0
    # Each H site oxidizes two ions per cycle. At 1 U (~µM) labile iron,
    # assume one accessible site per shell on average as in l01_iron.
    # At higher loads expose up to 18 H sites. Oxygen supply, pH and
    # delivery to the mineral are effective. Matrix import competes
    # for the same ions before either debit is applied.
    ferritin_load_per_u_h: float = 6.0

    def __post_init__(self):
        if not all(
            math.isfinite(v) and v >= 0.0
            for v in (
                self.initial_holo_nM,
                self.maturation_h,
                self.binding_per_nM_h,
                self.binding_kd_nM,
                self.entry_h,
                self.sorting_exit_h,
                self.reduction_pairs_s,
                self.ferrous_transport_s,
                self.rab_return_h,
                self.adaptor_capture_per_u_h,
                self.adaptor_release_h,
                self.initial_labile_u,
                self.ferritin_load_per_u_h,
            )
        ) or not all(
            math.isfinite(v) and 0.0 <= v <= 1.0
            for v in (self.initial_immature_fraction, self.slow_fraction, self.initial_ferritin_fill,
                      self.endosomal_fraction)
        ) or not (math.isfinite(self.ferritin_capacity_fe) and self.ferritin_capacity_fe > 0.0):
            raise ValueError("Transferrin amounts, rates and fractions must be physical")
        if not (self.sorting_exit_h < self.acid_release_h < math.inf and 0 < self.lumen_volume_ratio <= 1.):
            raise ValueError("Acid release must fit within the pilot sorting residence")

    @property
    def stages(self):
        return STAGES + matrix.STAGES if self.matrix_iron is not None else STAGES

    def matrix_contents(self, state):
        """Amounts read by respiratory cofactor occupancy on this same state."""
        if self.matrix_iron is None:
            return None
        return matrix.MatrixIronContents(*state[len(STAGES):len(STAGES) + 3])

    def initial(self, totals_u, *, medium_ml, matrix_sites=None):
        """Start with unoccupied mature TFRC at the surface before dosing."""
        x = np.zeros(len(self.stages))
        x[INDEX["immature_u"]] = self.initial_immature_fraction * totals_u["TFRC"]
        x[INDEX["labile_iron_u"]] = self.initial_labile_u
        x[INDEX["ferritin_iron_u"]] = (
            self.initial_ferritin_fill * self.ferritin_capacity_fe * ferritin_cages_u(totals_u)
        )
        if self.matrix_iron is not None:
            x[len(STAGES):] = self.matrix_iron.initial(matrix_sites, medium_ml=medium_ml)
        self.feed(x, medium_ml=medium_ml, add_holo_nM=self.initial_holo_nM)
        return x

    def feed(self, state, *, medium_ml, add_holo_nM=0.0, wash=False):
        """Wash free bath ligand and/or spike holo-Tf in place at fixed volume.

        Cell-associated ligand, all iron pools and the accumulated uptake
        remain continuous. Holo-Tf dissociating during chase returns to the
        bath and can rebind. This follows molecules across washout without
        assuming a fluorescence marker or stripping bound surface ligand.
        """
        if not math.isfinite(add_holo_nM) or add_holo_nM < 0.0:
            raise ValueError("Provide a finite nonnegative holo-transferrin dose in nM")
        holo, apo = INDEX["holo_pmol"], INDEX["apo_pmol"]
        if wash:
            state[INDEX["holo_washed_pmol"]] += state[holo]
            state[INDEX["apo_washed_pmol"]] += state[apo]
            state[holo] = state[apo] = 0.0
            if self.matrix_iron is not None:
                self.matrix_iron.wash(state[len(STAGES):], medium_ml=medium_ml)
        added = add_holo_nM * medium_ml  # 1 nM × 1 mL = 1 pmol
        state[holo] += added
        state[INDEX["holo_added_pmol"]] += added

    def flux(
        self, state, *, totals_u, completions_u_h, intrinsic_loss_h, activity,
        growth_h, pmol_per_u, medium_ml, death_h=0.0, matrix_sites=None, maturation_scale=1.0,
        non_tf_u_h=None, rapid_scale=1., entry_scale=1., acidification=1.,
        steap3_u, dmt1_u, nadph_mM,
    ):
        """Use current HeLa amounts and completed chains in the shared RHS.

        `totals_u`, `completions_u_h`, `intrinsic_loss_h` and `activity` are
        keyed by gene. `pmol_per_u` uses the live cell count. Cell death is
        a whole-well material loss and only appears in the exchange ledger.
        """
        base = state[:len(STAGES)]
        (holo, apo, immature, bound, sorting, waiting, loaded, labile, stored,
         added, holo_washed, apo_washed, lost_ligand, lost_iron, delivered,
         acidifying, ferric, ferrous, entered) = base

        # One site per mature TFRC protomer in the dimer. Use the total from
        # the shared expression balance, with zero free sites at the boundary.
        free = totals_u["TFRC"] - immature - bound - acidifying - sorting - waiting - loaded
        adaptor_free = totals_u["LZTFL1"] - loaded
        tf_activity = self.chemistry * activity["TFRC"]
        mature = self.maturation_h * max(0.0, immature) * maturation_scale
        capture = tf_activity * self.binding_per_nM_h * max(0.0, holo) / medium_ml * max(0.0, free)
        escape = self.binding_per_nM_h * self.binding_kd_nM * max(0.0, bound)
        # PMC3156180 and PMC393798 describe Fe release at acidic endosomal
        # pH and apo-Tf release at the plasma membrane. Replace the
        # direct delivery in l01_tfr2. Only released apo-Tf can return.
        enter = tf_activity * self.entry_h * max(0.0, bound) * entry_scale
        release = self.acid_release_h * max(0., acidification) * max(0., acidifying)
        after_release_h = self.sorting_exit_h / (1. - self.sorting_exit_h / self.acid_release_h)
        rapid = (1.0 - self.slow_fraction) * after_release_h * max(0.0, sorting) * rapid_scale
        divert = self.slow_fraction * after_release_h * max(0.0, sorting)
        rab = self.rab_return_h * max(0.0, waiting)
        dock = (activity["LZTFL1"] * self.adaptor_capture_per_u_h
                * max(0.0, adaptor_free) * max(0.0, waiting))
        return_loaded = self.adaptor_release_h * max(0.0, loaded)

        # TFRC retirement uses the expression rate in every form. Loss of
        # loaded LZTFL1 otherwise sends the receptor and ligand back to the
        # waiting pool. Receptor return frees the retained adaptor and apo-Tf.
        receptor_loss = intrinsic_loss_h["TFRC"]
        receptor_exit = receptor_loss + growth_h
        adaptor_loss = intrinsic_loss_h["LZTFL1"] * loaded
        return_apo = rapid + rab + return_loaded

        cages = ferritin_cages_u(totals_u)
        free_fe = max(0.0, self.ferritin_capacity_fe * cages - stored)
        open_cages = activity["FTH1"] * free_fe / self.ferritin_capacity_fe
        available = max(0., labile)
        active_sites = H_PER_CAGE * available / (H_PER_CAGE - 1 + available)
        store = self.chemistry * 2 * self.ferritin_load_per_u_h * open_cages * active_sites
        matrix_readouts = {}
        matrix_u = matrix_import = background_in = background_ledger = matrix_loss = 0.0
        matrix_change = None
        if self.matrix_iron is not None:
            matrix_state = state[len(STAGES):]
            matrix_flux = self.matrix_iron.flux(
                matrix_state, sites=matrix_sites, cyt_labile_u=labile, ferritin_request_u_h=store,
                growth_h=growth_h, pmol_per_u=pmol_per_u, medium_ml=medium_ml, chemistry=self.chemistry,
                non_tf_u_h=non_tf_u_h,
            )
            store, matrix_import, background_in, matrix_loss = (
                matrix_flux.ferritin_u_h, matrix_flux.imported_u_h, matrix_flux.background_u_h,
                matrix_flux.lost_u_h,
            )
            matrix_u = self.matrix_contents(state).intracellular_u
            background_ledger = matrix_state[3] - matrix_state[4]
            matrix_change, matrix_readouts = matrix_flux.dstate_h, matrix_flux.readouts
        # Use the faster intrinsic chain loss as an assumed iron release
        # hazard. Expression accounts for protein turnover. This absorbs
        # l09_ferritin's NCOA4-dependent lysosomal route for the short chase.
        release_iron = max(intrinsic_loss_h["FTH1"], intrinsic_loss_h["FTL"]) * stored
        # Ferric and ferrous states count atoms, not the pairs used in
        # l11_steap3. One cytosolic NADPH donates two electrons per pair.
        # Borrow 5 µM Fe(III) from the ferric-NTA assay (PMID 26205815).
        # FAD and b-heme loading are permissive. Assume 1 µM free NADPH
        # half saturation. DMT1 uses a 2 µM ferrous scale borrowed from
        # low-pH human isoforms in Xenopus (PMID 17293870). The driving
        # force is a relative pump service, not an endosomal pH estimate.
        ferric_micromolar = max(0., ferric) / self.lumen_volume_ratio
        ferrous_micromolar = max(0., ferrous) / self.lumen_volume_ratio
        reduction = (3600 * self.reduction_pairs_s * self.endosomal_fraction * max(0., steap3_u)
                     * ferric_micromolar / (5. + ferric_micromolar)
                     * max(0., nadph_mM) / (.001 + max(0., nadph_mM)))
        iron_in = (3600 * self.ferrous_transport_s * self.endosomal_fraction * max(0., dmt1_u)
                   * ferrous_micromolar / (2. + ferrous_micromolar) * min(1., max(0., acidification)))
        cell_ligand = bound + acidifying + sorting + waiting + loaded
        cell_iron = FE_PER_HOLO * (bound + acidifying) + ferric + ferrous + labile + stored + matrix_u
        ligand_exit = (receptor_loss + death_h) * cell_ligand * pmol_per_u
        iron_exit = (receptor_loss * FE_PER_HOLO * (bound + acidifying)
                     + death_h * cell_iron + matrix_loss) * pmol_per_u

        dstate = np.array((
            (escape - capture) * pmol_per_u,
            return_apo * pmol_per_u,
            completions_u_h["TFRC"] - mature - receptor_exit * immature,
            capture - escape - enter - receptor_exit * bound,
            release - rapid - divert - receptor_exit * sorting,
            divert - rab - dock + adaptor_loss - receptor_exit * waiting,
            dock - return_loaded - adaptor_loss - receptor_exit * loaded,
            iron_in + background_in - store - matrix_import + release_iron - growth_h * labile,
            store - release_iron - growth_h * stored,
            0.0,
            0.0,
            0.0,
            ligand_exit,
            iron_exit,
            iron_in * pmol_per_u,
            enter - release - receptor_exit * acidifying,
            FE_PER_HOLO * release - 2 * reduction - growth_h * ferric,
            2 * reduction - iron_in - growth_h * ferrous,
            FE_PER_HOLO * enter * pmol_per_u,
        ))
        if matrix_change is not None:
            dstate = np.concatenate((dstate, matrix_change))

        return TransferrinFlux(dstate, {
            **{f"tf_{name}": amount for name, amount in zip(STAGES, base, strict=True)},
            **matrix_readouts,
            "tf_holo_nM": holo / medium_ml,
            "tf_tfrc_total_u": totals_u["TFRC"],
            "tf_tfrc_matured_u_h": mature,
            "tf_tfrc_free_u": free,
            "tf_tfrc_surface_u": free + bound,
            "tf_rapid_return_u_h": rapid,
            "tf_lztfl1_free_u": adaptor_free,
            "tf_cell_ligand_u": cell_ligand,
            "tf_ferritin_cages_u": cages,
            "tf_ferritin_free_capacity_u": free_fe,
            "tf_iron_delivery_u_h": iron_in,
            "tf_acid_release_u_h": release,
            "tf_steap3_nadph_u_h": reduction,
            "tf_steap3_endosomal_u": self.endosomal_fraction * max(0., steap3_u),
            "tf_dmt1_endosomal_u": self.endosomal_fraction * max(0., dmt1_u),
            "tf_iron_storage_u_h": store,
            "tf_ligand_balance_pmol": (
                holo + apo + pmol_per_u * cell_ligand + holo_washed + apo_washed + lost_ligand - added
            ),
            # Whole-well invariant after dose and boundary exchanges,
            # including initial intracellular and unbound bath iron.
            "tf_accounted_background_iron_pmol": (
                FE_PER_HOLO * (holo + holo_washed - added) + pmol_per_u * cell_iron + lost_iron
                + background_ledger
            ),
        })
