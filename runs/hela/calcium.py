"""Shared HeLa calcium pools and the calcium/calmodulin service.

State stores total exchangeable calcium, including rapidly bound ions, in
fmol per living cell. The finite culture bath, cumulative medium changes
and calcium retained in dead cells use pmol per well. Organelle transport
and reversible binding partition this same element stock.
"""

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq


GENES = (
    ("ATP2A1", "O14983"), ("ATP2A2", "P16615"), ("ATP2A3", "Q93084"),
    ("ATP2B1", "P20020"), ("ATP2B3", "Q16720"), ("ATP2B4", "P23634"),
    ("NPTN", "Q9Y639"), ("BSG", "P35613"), ("CALR", "P27797"),
    ("ITPR1", "Q14643"), ("ITPR2", "Q14571"), ("ITPR3", "Q14573"),
    ("MCU", "Q8NE86"), ("MCUB", "Q9NWR8"), ("SMDT1", "Q9H4I9"),
    ("MICU1", "Q9BPX6"), ("MICU2", "Q8IYU8"),
    ("SLC8B1", "Q6J4K2"), ("GHITM", "Q9H3K2"),
    ("STIM1", "Q13586"), ("STIM2", "Q9P246"), ("EEF2K", "O00418"),
    ("ORAI1", "Q96D31"),
)
SERCA = ("ATP2A1", "ATP2A2", "ATP2A3")
PMCA = ("ATP2B1", "ATP2B3", "ATP2B4")
ITPR = ("ITPR1", "ITPR2", "ITPR3")
STAGES = (
    "cyt_exchangeable_calcium_fmol", "er_exchangeable_calcium_fmol",
    "matrix_exchangeable_calcium_fmol", "bath_calcium_pmol",
    "calcium_medium_exchange_pmol", "calcium_cell_loss_pmol",
)
CYT, ER, MATRIX, BATH, MEDIUM_EXCHANGE, CELL_LOSS = range(len(STAGES))
INDEX = {name: index for index, name in enumerate(STAGES)}


@dataclass(frozen=True)
class Parameters:
    # Bulk HeLa ER rest 500–600 µM with low-affinity aequorin
    # (doi:10.1152/physiologyonline.1999.14.4.161, PMID 9348278);
    # use 0.10 µM cytosolic and matrix rest (doi:10.1038/srep19316).
    # ER lumen water is assumed to occupy 0.20 pL at 0.94 pL cytosol.
    resting_cyt_uM: float = 0.10
    resting_er_uM: float = 500.0
    resting_matrix_uM: float = 0.10
    er_cyt_volume_ratio: float = 0.20 / 0.94
    # Effective background buffering excludes the explicit CaM and CALR
    # sites. ER Bmax gives ~5 mM bound at rest, within total ER estimates
    # in the same review. Matrix ratio is an assumed low-load buffer.
    cyt_total_to_free: float = 50.0
    matrix_total_to_free: float = 20.0
    er_background_sites_uM: float = 15000.0
    er_background_kd_uM: float = 1000.0
    # One structural and 20 low-affinity sites per delivered calreticulin
    # chain (PMID 1939178). Use the 1 mM low-affinity scale summarized
    # in doi:10.1152/physrev.00042.2022 for the exchangeable C-terminal sites.
    calr_luminal_fraction: float = 0.85
    calr_low_affinity_sites: float = 20.0
    calr_low_kd_uM: float = 1000.0
    calr_high_kd_uM: float = 10.0
    # CALM1/2/3 encode sequence-identical chains and have no exact
    # quantitative HeLa protein match. A single replaceable CaM pool
    # uses 5 µM within the estimated 2–10 µM mammalian range (PMC11413395).
    # Assume 2% available to these two clients and effective Ca midpoints
    # accounting for higher affinity on client binding (PMC6463706).
    cam_total_uM: float = 5.0
    cam_accessible_fraction: float = 0.02
    cam_c_half_uM: float = 0.25
    cam_n_half_uM: float = 1.0
    cam_eef2k_apo_kd_uM: float = 0.12
    cam_eef2k_ca_kd_uM: float = 0.035
    cam_pmca_kd_uM: float = 0.05
    # Apparent SERCA2b and SERCA3 calcium midpoints follow human HEK293
    # assays (doi:10.1152/ajpcell.00650.2008). Turnover 5/s borrows
    # SERCA2b in PMC3776162. Use it across isoforms as an effective upper
    # scale with 50% ER accessibility and assumed common ATP Km.
    serca_turnover_s: float = 5.0
    serca_er_fraction: float = 0.50
    serca_atp_half_mM: float = 0.20
    pmca_surface_fraction: float = 0.50
    nptn_accessible_fraction: float = 0.70
    # BSG also serves other surface clients, including MCT. Only an
    # assumed separate 10% of translated BSG is available to PMCA.
    bsg_pmca_fraction: float = 0.10
    pmca_turnover_s: float = 6.0
    pmca_ca_half_uM: float = 0.50
    pmca_atp_half_mM: float = 0.5195
    # No imposed IP3 stimulus. An independently supplied IP3 signal can
    # gate homologous channels from the common ER reservoir. Effective
    # conductance folds contact and duty cycle into a replaceable rate.
    itpr_accessible_fraction: float = 0.25
    itpr_ions_per_s: float = 60.0
    itpr_drive_half_uM: float = 250.0
    # Cooperative MCU gate borrowed from WT HEK uptake (PMC9557913).
    # The midpoint, basal pore turnover and ATP-drive proxy are effective
    # assumptions for the mean bulk HeLa cytosol and mitochondrial matrix.
    mcu_half_uM: float = 0.50
    mcu_substrate_half_uM: float = 0.30
    mcu_ions_per_s: float = 10.0
    matrix_drive_half_mM: float = 0.30
    # Reversible H/Ca exchange convention from l03_slc8b1/l08_ghitm.
    # 2 H per Ca and H ratio 2 are model assumptions, with chemistry
    # buffered, distinct from directly observed NCLX H/Ca exchange.
    outer_inner_h_ratio: float = 2.0
    efflux_half_uM: float = 0.20
    nclx_reference_share: float = 0.75
    # Gibco DMEM 11966 contains 200 mg/L CaCl2 (1.802 mM total Ca).
    # Treat the exchangeable bath as available in this illustrative prep.
    bath_initial_mM: float = 1.80
    bath_half_mM: float = 0.50
    # Store-operated entry is eligible only with a matched ORAI1 chain.
    # About 200 activated HeLa channels at <6300 Ca/s each (PMC7958290).
    # Absorb limited contact/duty in 10% of measured pores and 500 ions/s.
    orai_surface_fraction: float = 0.10
    orai_ions_per_s: float = 500.0
    stim_er_half_uM: float = 250.0


@dataclass(frozen=True)
class Availability:
    cyt_uM: float
    er_uM: float
    matrix_uM: float
    cam_fraction: float
    aralar_scale: float
    cam_free_uM: float
    cam_ca4_uM: float
    cam_bound_calcium_uM: float
    pmca_bound_fraction: float


@dataclass(frozen=True)
class CalciumFlux:
    dstate_h: np.ndarray
    atp_to_adp_fmol_h: float
    phosphate_released_fmol_h: float
    mitochondrial_charge_fmol_h: float
    mitochondrial_proton_entry_fmol_h: float
    readouts: dict[str, float]


def _hill(value, half, power=1):
    scaled = value / half
    activation = scaled ** power
    return activation / (1.0 + activation)


def _resolve_free(total, bound):
    return brentq(lambda free: free + bound(free) - total, 0.0, total, xtol=1e-10) if total > 0.0 else 0.0


class Calcium:
    stages = STAGES
    size = len(STAGES)

    def __init__(self, reference_u, *, cytosol_pl, matrix_pl, reference_atp_mM,
                 reference_matrix_atp_mM, reference_growth_h, reference_cam_fraction=0.70,
                 parameters=Parameters()):
        self.p = p = parameters
        self.cytosol_pl = float(cytosol_pl)
        self.er_pl = float(self.cytosol_pl * p.er_cyt_volume_ratio)
        self.matrix_pl = float(matrix_pl)
        self._fmol_per_u = self.cytosol_pl * 0.001
        self._reference_matrix_drive = _hill(reference_matrix_atp_mM, p.matrix_drive_half_mM)
        c = self._chains(reference_u)
        cyt, er, matrix = p.resting_cyt_uM, p.resting_er_uM, p.resting_matrix_uM
        calr = self._calr(c)
        self._initial_cell = np.array((
            (cyt + self._cyt_bound(cyt)) * self._fmol_per_u,
            (er + self._er_bound(er, calr)) * self.er_pl * 0.001,
            matrix * p.matrix_total_to_free * self.matrix_pl * 0.001,
        ))
        self.reference_cam_fraction = float(reference_cam_fraction)
        pmca_sites = self._pmca_sites(c)
        _, cam_bound, pmca_bound = self._cam_service(cyt, c["EEF2K"], pmca_sites)
        self._reference_cam_bound = cam_bound
        serca, serca_atp = self._serca(cyt, reference_atp_mM, c)
        pmca = self._pmca(cyt, reference_atp_mM, pmca_sites, pmca_bound)
        mcu = self._mcu(cyt, reference_matrix_atp_mM, c)
        growth = reference_growth_h * self._initial_cell
        # Infer the three unresolved resting flows once. Live protein and
        # substrate perturbations retain these coefficients. At low entry
        # capacity, only a signed back-exchange would balance the imposed
        # reference, so allow the resting leak to bottom out at zero.
        self._er_leak_fmol_h_per_uM = max(0.0, serca - growth[ER]) / (er - cyt)
        self._bath_in_fmol_h = (pmca + growth.sum()) / self._bath_gate(p.bath_initial_mM, cyt)
        shape = self._return_shape(cyt, matrix)
        return_fmol_h = max(0.0, mcu - growth[MATRIX])
        shares = (p.nclx_reference_share, 1.0 - p.nclx_reference_share)
        routes = tuple((gene, share) for gene, share in
                       zip(("SLC8B1", "GHITM"), shares, strict=True) if c[gene] > 0)
        total_share = sum(share for _, share in routes)
        self._return_rate = {
            gene: return_fmol_h * share / (total_share * shape * c[gene])
            for gene, share in routes
        } if total_share > 0.0 and shape > 0.0 else {}
        self.reference_atp_to_adp_fmol_h = serca_atp + pmca
        self.reference_mitochondrial_charge_fmol_h = 2.0 * mcu
        self.reference_aralar_scale = 1.0

    @staticmethod
    def _chains(active_u):
        return {gene: max(0.0, float(active_u.get(gene, 0.0)))
                for gene, _ in GENES}

    def _calr(self, c):
        return self.p.calr_luminal_fraction * c["CALR"] * self.cytosol_pl / self.er_pl

    def _cam_lobes(self, cyt):
        return (_hill(cyt, self.p.cam_c_half_uM, 2), _hill(cyt, self.p.cam_n_half_uM, 2))

    def _cyt_bound(self, cyt):
        c_lobe, n_lobe = self._cam_lobes(cyt)
        return (self.p.cyt_total_to_free - 1.0) * cyt + 2.0 * self.p.cam_total_uM * (c_lobe + n_lobe)

    def _er_bound(self, er, calr):
        p = self.p
        background = p.er_background_sites_uM * _hill(er, p.er_background_kd_uM)
        recognized = calr * (_hill(er, p.calr_high_kd_uM)
                             + p.calr_low_affinity_sites * _hill(er, p.calr_low_kd_uM))
        return background + recognized

    def _pmca_sites(self, c):
        p = self.p
        pumps = p.pmca_surface_fraction * sum(c[gene] for gene in PMCA)
        partners = p.nptn_accessible_fraction * c["NPTN"] + p.bsg_pmca_fraction * c["BSG"]
        return min(pumps, partners)

    def _cam_service(self, cyt, eef2k, pmca):
        p = self.p
        c_lobe, n_lobe = self._cam_lobes(cyt)
        pool = p.cam_accessible_fraction * p.cam_total_uM
        # Apo-CaM can bind the kinase; Ca binding strengthens the contact
        # (PMID 31626716). The two clients partition a common accessible
        # pool. Use a C-lobe proxy for PMCA stimulation, whose apo rate
        # remains available. Unresolved clients are in the inaccessible share.
        kinase_affinity = ((1.0 - n_lobe) / p.cam_eef2k_apo_kd_uM
                           + n_lobe / p.cam_eef2k_ca_kd_uM)
        pump_affinity = c_lobe / p.cam_pmca_kd_uM

        def fraction(free, affinity):
            return free * affinity / (1.0 + free * affinity)

        def bound(free):
            return eef2k * fraction(free, kinase_affinity) + pmca * fraction(free, pump_affinity)

        free = _resolve_free(pool, bound)
        return free, fraction(free, kinase_affinity), fraction(free, pump_affinity)

    def available(self, state, *, active_u):
        return self._available(state, self._chains(active_u))

    def _available(self, state, c):
        p = self.p
        cyt = _resolve_free(state[CYT] / self._fmol_per_u, self._cyt_bound)
        calr = self._calr(c)
        er = _resolve_free(1000.0 * state[ER] / self.er_pl, lambda free: self._er_bound(free, calr))
        matrix = 1000.0 * max(0.0, state[MATRIX]) / (self.matrix_pl * p.matrix_total_to_free)
        free_cam, kinase_cam, pmca_cam = self._cam_service(cyt, c["EEF2K"], self._pmca_sites(c))
        relative_occ = kinase_cam / self._reference_cam_bound if self._reference_cam_bound > 0.0 else 0.0
        cam_fraction = min(1.0, self.reference_cam_fraction * relative_occ)
        c_lobe, n_lobe = self._cam_lobes(cyt)
        # l03_slc25a12 retains basal transport plus one Ca-stimulated arm.
        # 0.30 µM midpoint from isolated mouse mitochondria (PMID 17213189).
        # SLC25A13 remains independent of Ca (reconstituted human citrin,
        # PMC11539162). Do not scale other shuttle enzymes.
        aralar = (1.0 + _hill(cyt, 0.30)) / (1.0 + _hill(p.resting_cyt_uM, 0.30))
        return Availability(cyt, er, matrix, cam_fraction, aralar, free_cam,
                            p.cam_total_uM * c_lobe * n_lobe,
                            2.0 * p.cam_total_uM * (c_lobe + n_lobe), pmca_cam)

    def _serca(self, cyt, atp, c):
        p = self.p
        # l01_serca1/l10_serca use 2 Ca/ATP. l11_atp2a3 retains a
        # replaceable 1 Ca/ATP effective coupling for low-affinity SERCA3.
        cycles = tuple(
            3600.0 * p.serca_turnover_s * p.serca_er_fraction * self._fmol_per_u
            * c[gene] * _hill(cyt, half, 2) * _hill(atp, p.serca_atp_half_mM)
            for gene, half in zip(SERCA, (0.40, 0.25, 1.10), strict=True)
        )
        return 2.0 * (cycles[0] + cycles[1]) + cycles[2], sum(cycles)

    def _pmca(self, cyt, atp, pmca_sites, cam_fraction):
        p = self.p
        # One Ca/ATP (l08_pmca1/l08_pmca4/l10_pmca3). PMCA1 ATP Km
        # from purified human PMCA1:NPTN (PMID 30190470). Borrow the
        # same ATP and Ca scales for the other matched PMCA classes.
        return (3600.0 * p.pmca_turnover_s * self._fmol_per_u * pmca_sites
                * _hill(cyt, p.pmca_ca_half_uM) * _hill(atp, p.pmca_atp_half_mM)
                * (0.35 + 0.65 * cam_fraction))

    def _itpr(self, cyt, er, ip3, c):
        p = self.p
        # l05_itpr1/l08_itpr2/l08_itpr3. Four occupied gates and four
        # chains per homotetramer. Apply the measured ITPR2 conditional
        # relative shift (PMC3556037) and IP3R3's Ca bell (PMID 37898605).
        ip3_type_1 = _hill(ip3, 0.10) ** 4
        ip3_type_2 = _hill(ip3, 0.166) ** 4
        gates = (ip3_type_1, ip3_type_2, ip3_type_1 * _hill(cyt, 0.10) / (1.0 + cyt))
        channels = sum(c[gene] * gate for gene, gate in zip(ITPR, gates, strict=True)) * 0.25
        drive = (er - cyt) / (p.itpr_drive_half_uM + abs(er - cyt))
        return 3600.0 * self._fmol_per_u * p.itpr_ions_per_s * p.itpr_accessible_fraction * channels * drive

    def _mcu(self, cyt, matrix_atp, c, matrix_drive=None):
        p = self.p
        total = c["MCU"] + c["MCUB"]
        q = c["MCU"] / total if total > 0.0 else 0.0
        # Up to 4 EMRE for each four-chain pore, one each of MICU1/2.
        # As in l08_mcub, regard mixed tetramers as nonconducting.
        complete = min(total * 0.25, c["SMDT1"] * 0.25, c["MICU1"], c["MICU2"]) * q ** 4
        if matrix_drive is None:
            drive = _hill(matrix_atp, p.matrix_drive_half_mM)
            matrix_drive = drive / self._reference_matrix_drive if self._reference_matrix_drive > 0.0 else drive
        return (3600.0 * self._fmol_per_u * p.mcu_ions_per_s * complete * max(0.0, matrix_drive)
                * _hill(cyt, p.mcu_half_uM, 4) * _hill(cyt, p.mcu_substrate_half_uM))

    def _return_shape(self, cyt, matrix):
        p = self.p
        outward = p.outer_inner_h_ratio ** 2 * matrix
        return (outward - cyt) / (p.efflux_half_uM + outward + cyt)

    def _bath_gate(self, bath_mM, cyt):
        p = self.p
        return max(0.0, bath_mM - cyt * 0.001) / (p.bath_half_mM + bath_mM)

    def _orai(self, er, c, bath_gate):
        p = self.p
        rest_open = 1.0 - _hill(p.resting_er_uM, p.stim_er_half_uM, 4)
        open_fraction = max(0.0, 1.0 - _hill(er, p.stim_er_half_uM, 4) - rest_open) / (1.0 - rest_open)
        # Approximate the active contact capacity with six ORAI1 and six
        # STIM chains (PMC7958290, uncertain in-cell STIM stoichiometry).
        channels = min(p.orai_surface_fraction * c["ORAI1"], c["STIM1"] + c["STIM2"]) / 6.0
        return 3600.0 * self._fmol_per_u * p.orai_ions_per_s * channels * open_fraction * bath_gate

    @staticmethod
    def _medium_factor(medium_ml):
        if not math.isfinite(medium_ml) or medium_ml <= 0.0:
            raise ValueError("Calcium requires a finite positive bath volume")
        return 1.0e6 * medium_ml  # pmol per mM

    def initial(self, *, medium_ml):
        return np.r_[self._initial_cell, self.p.bath_initial_mM * self._medium_factor(medium_ml), 0.0, 0.0]

    def feed(self, state, *, medium_ml, add_calcium_mM=0.0, wash=False, replacement_calcium_mM=None):
        updated = np.array(state, dtype=float, copy=True)
        factor = self._medium_factor(medium_ml)
        replacement = self.p.bath_initial_mM if replacement_calcium_mM is None else replacement_calcium_mM
        new_bath = (replacement * factor if wash else updated[BATH]) + add_calcium_mM * factor
        if not math.isfinite(new_bath) or new_bath < 0.0:
            raise ValueError("A calcium medium change must leave a finite nonnegative bath")
        updated[MEDIUM_EXCHANGE] += new_bath - updated[BATH]
        updated[BATH] = new_bath
        return updated

    def flux(self, state, *, active_u, atp_mM, matrix_atp_mM, growth_h, death_h, cells,
             medium_ml, ip3_uM=0.0, matrix_drive=None, availability=None):
        c = self._chains(active_u)
        a = self._available(state, c) if availability is None else availability
        cyt, er, matrix = a.cyt_uM, a.er_uM, a.matrix_uM
        bath = max(0.0, state[BATH]) / self._medium_factor(medium_ml)
        bath_gate = self._bath_gate(bath, cyt)
        base_in = self._bath_in_fmol_h * bath_gate
        orai = self._orai(er, c, bath_gate)
        atp = max(0.0, atp_mM)
        serca, serca_atp = self._serca(cyt, atp, c)
        pmca = self._pmca(cyt, atp, self._pmca_sites(c), a.pmca_bound_fraction)
        er_leak = self._er_leak_fmol_h_per_uM * (er - cyt)
        ip3 = self._itpr(cyt, er, max(0.0, ip3_uM), c)
        mcu = self._mcu(cyt, max(0.0, matrix_atp_mM), c, matrix_drive)
        shape = self._return_shape(cyt, matrix)
        nclx = self._return_rate.get("SLC8B1", 0.0) * c["SLC8B1"] * shape
        ghitm = self._return_rate.get("GHITM", 0.0) * c["GHITM"] * shape
        inward = base_in + orai - pmca
        to_er = serca - er_leak - ip3
        to_matrix = mcu - nclx - ghitm
        per_cell = np.array((inward - to_er - to_matrix, to_er, to_matrix))
        per_cell -= growth_h * state[:BATH]
        count_factor = 0.001 * cells  # fmol per cell to pmol per well
        retained = float(np.sum(state[:BATH])) * count_factor
        dstate_h = np.r_[per_cell, -inward * count_factor, 0.0, death_h * retained]
        atp_h = serca_atp + pmca
        return CalciumFlux(
            dstate_h, atp_h, atp_h, 2.0 * mcu, 2.0 * (nclx + ghitm),
            {"ca_cyt_free_uM": cyt, "ca_er_free_uM": er, "ca_matrix_free_uM": matrix,
             "ca_bath_mM": bath, "ca_cyt_total_fmol": float(state[CYT]),
             "ca_er_total_fmol": float(state[ER]), "ca_matrix_total_fmol": float(state[MATRIX]),
             "ca_cam_free_uM": a.cam_free_uM, "ca_cam_ca4_uM": a.cam_ca4_uM,
             "ca_cam_bound_calcium_uM": a.cam_bound_calcium_uM,
             "ca_eef2k_cam_fraction": a.cam_fraction, "ca_aralar_scale": a.aralar_scale,
             "ca_pmca_fmol_h": pmca, "ca_serca_fmol_h": serca,
             "ca_er_leak_fmol_h": er_leak, "ca_itpr_fmol_h": ip3,
             "ca_mcu_fmol_h": mcu, "ca_nclx_fmol_h": nclx, "ca_ghitm_fmol_h": ghitm,
             "ca_basal_entry_fmol_h": base_in, "ca_orai_fmol_h": orai,
             "ca_pump_atp_to_adp_fmol_h": atp_h,
             "ca_medium_exchange_pmol": float(state[MEDIUM_EXCHANGE]),
             "ca_cell_loss_pmol": float(state[CELL_LOSS]),
             "ca_elemental_total_pmol": (retained + state[BATH] + state[CELL_LOSS] - state[MEDIUM_EXCHANGE])},
        )
