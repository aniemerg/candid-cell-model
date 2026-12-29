"""Human-GEM MAR06031, MAR06001 MAR06015 MAR06016 and MAR06038. PMID 22878645, expressed MCT1 transports
both acetate and formate in oocytes. This does not establish an
obligatory exchange. Approximate a pair of opposite proton-coupled
trips as a single event, cancelling the proton movements. Restrict
acetate and formate to paired transport. Compare acetate for ACSS2
as external formate varies with an equal lactate load. Each acid
is separately conserved between cytosol and bath.

For acetoacetate use the midpoint of the reported MCT1
oocyte range 4-6 mM (Bröer et al., 1998) at assumed 1 mM/U.
Acetoacetate competes with formate for paired acetate transport
and supplies AACS from a bath pulse. Use 0.7 mM from the same
MCT1 measurements for pyruvate. Compare LDH and MPC substrate
as extracellular acetate rises at fixed cytosolic pyruvate.
MAR04928 and RHEA:64721 motivate unpaired pyruvate entry
and its reverse. MAR04976 likewise permits acetoacetate entry
without acetate counterflow. Compare AACS use and pyruvate entry
with empty acetate pools at varied external ketone load. A vacant opposite acid site allows a single trip
taking one proton. Compare MPC flux with SMCT1 and MCT2 absent.
Pyruvate entry can deplete MTHFD1 substrate via formate loss.
Lactate from LDH can instead bring in formate. Use the l10_mct1
1 U lactate occupancy scale, allowing only paired trips on capacity
remaining after unpaired lactate requests.

MAR20193 and PMID 32946811 (exercising muscle) motivate release
of monoprotonated succinate with a second coupled proton. Assume
a proton availability of 1 U gives a 1/41 monoanion fraction,
roughly pH 7.2 vs pKa2 5.6. This is a proxy in a buffered cell.
Assume 1 U midpoint for that form. Compare matrix succinate delivery
by DIC and bath succinate at fixed BBOX1 input as acid rises.
Restrict to the outward pulse with a dilute bath.

MAR06039: use colonic MCT1 (PMID 11882670) instead of assigning
butyrate to uncertain SLC16A4/5. Assume 1 mM apparent scale as for
acetate. Follow ACOT9-derived C4 through cytosol to bath, counting
one formate returning per paired export. Matrix passage approximates
butyric acid (pKa ~4.82) by the acetate partition and permeability.
Compare ACSM6 charging at different extracellular formate amounts.

MAR05018. Connect extracellular R-3-hydroxybutyrate to cardiac
matrix delivery. Use the same 12.7 U sensitivity estimate as
l08_cardiac_mct1, extrapolated from the L isomer (PMID 8557697).
Compare BDH1 NADH supply with and without bath ketone at fixed
acetoacetate. Each net surface entry transfers one proton. Include
both ketone forms and all three compartments in the C4 balance.

MAR06054. Include paired outward R-3-hydroxybutyrate with
return of S-2-hydroxybutyrate on the same surface carrier.
Assume identical transfer efficiency to the acetoacetate pair,
with separate occupancy weights. Compare BDH1 substrate and
acetoacetate uptake after LDHB generates the alpha isomer.
Two opposing proton trips cancel. Keep both C4 isomers separate.

MAR11442. Select the GEM MCT1 alternative as a hypothesis.
Borrow pyruvate proton coupling and assign a tenfold higher
midpoint (7 mM at 1 mM/U) to the aromatic keto acid. No measured
human phenylpyruvate affinity assumed. Compare TAT reverse transfer
with changing pyruvate load. Each transported C9 moves one proton,
with no direct transfer of phenylalanine or mitochondrial product.

MAR06027. PMC6333934, colonic H-coupled MCT1 uptake of
butyrate. Retain the existing butyrate scale and permit return
of the empty carrier, with no assumed AKG translocation. Compare
matrix C4 availability under an acid gradient without formate.
Each unpaired net entry transfers one proton to the cytosol.

MAR06006 couples LDHB-derived S-2-hydroxybutyrate to ketone
uptake. Borrow the racemate comparison scale of 2.6 mM in the
MCT table of PMC2270204 as a proxy, not a human S-isomer Km.
Compare AACS supply at fixed acetoacetate while varying CTH input.
Keep this pool separate from 3-hydroxybutyrate.

MAR03858 adds D-lactate transport into the HAGH product pool.
Borrow the 70 U sensitivity choice for MCT1 (>60 mM D-isomer
apparent Km in PMC2270204 at 1 mM/U). Compare LDHD substrate
during a bath pulse as L-lactate competes. Each single trip
moves one proton. No interconversion of lactate stereoisomers.

Use existing MCT1 amounts and lifetime. Whole hepatocyte copies
do not specify the fraction in an active surface complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l10_mct1 as mct
from runs.contributions.l08_cardiac_mct1 import bhb
from runs.contributions.l05_tat_phe import phenylpyruvate
from runs.contributions.l03_acsm6 import acid as matrix_butyrate
from runs.contributions.l08_matrix_acetate import NeutralAcidTransfer
from runs.contributions.l03_hagh import acid as d_lactate
from runs.contributions.l03_bbox1 import succinate
from runs.contributions.l05_lss import formate
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l07_aacs import acetoacetate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_hbd import hydroxy
from runs.contributions.l11_smct1 import outside as pyr_out, pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PairedTrips(Component):
    source = (
        "Reserve nominal l10_mct1 lactate occupancy first. Two translocations "
        "per T leave at most one pair per T. Assume independent acid binding "
        "with formate tenfold weaker than acetate for sensitivity (poor "
        "substrate, Halestrap and Meredith 2004), symmetric 1 U proton scales."
    )
    active: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    fi: Stock = reads_amount(U)
    fo: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    proton_half = parameter(40 * U, within=(0.001, 1000))
    ks = parameter(1 * U, within=(0.001, 1000))
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    xi: Stock = reads_amount(U)
    xo: Stock = reads_amount(U)
    kx = parameter(2.6 * U, within=(0.001, 1000))
    di: Stock = reads_amount(U)
    do: Stock = reads_amount(U)
    ri: Stock = reads_amount(U)
    ro: Stock = reads_amount(U)
    kr = parameter(12.7 * U, within=(0.001, 1000))
    aromatic: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    kh = parameter(7 * U, within=(0.001, 1000))
    kd = parameter(70 * U, within=(0.001, 1000))
    kb = parameter(1 * U, within=(0.001, 1000))
    kp = parameter(0.7 * U, within=(0.001, 1000))
    kk = parameter(5 * U, within=(0.001, 1000))
    pair_rate = parameter(1 / T, nonnegative=True)
    ka = parameter(1 * U, within=(0.001, 1000))
    kf = parameter(10 * U, within=(0.001, 1000))
    _free = (1 * U + hi + ho) / (1 * U + hi + ho + (hi * li + ho * lo) / (1 * U))
    _ready = pair_rate * active * _free * hi / (hi + 1 * U) * ho / (ho + 1 * U)
    _mono = si / ks * hi / (hi + proton_half)
    _in = 1 + ri / kr + aromatic / kh + di / kd + xi / kx + bi / kb + _mono + ai / ka + fi / kf + ki / kk + pi / kp + li / (1 * U)
    _out = 1 + ro / kr + bath / kh + do / kd + xo / kx + bo / kb + ao / ka + fo / kf + ko / kk + po / kp + lo / (1 * U)
    _scale = _ready / _in / _out
    _single = 2 * pair_rate * active * _free / _in / _out
    bhb_entry = cycle(rate=_single * ho / (ho + 1 * U) * ro / kr,
                      per_cycle=[move(1, ro, ri), move(1, ho, hi)], publish_extent=True)
    bhb_exit = cycle(rate=_single * hi / (hi + 1 * U) * ri / kr,
                     per_cycle=[move(1, ri, ro), move(1, hi, ho)], publish_extent=True)
    phe_in = cycle(rate=_single * ho / (ho + 1 * U) * bath / kh,
                   per_cycle=[move(1, bath, aromatic), move(1, ho, hi)], publish_extent=True)
    phe_out = cycle(rate=_single * hi / (hi + 1 * U) * aromatic / kh,
                    per_cycle=[move(1, aromatic, bath), move(1, hi, ho)], publish_extent=True)
    c4_entry = cycle(rate=_single * ho / (ho + 1 * U) * bo / kb,
                     per_cycle=[move(1, bo, bi), move(1, ho, hi)], publish_extent=True)
    c4_exit = cycle(rate=_single * hi / (hi + 1 * U) * bi / kb,
                    per_cycle=[move(1, bi, bo), move(1, hi, ho)], publish_extent=True)
    d_entry = cycle(rate=_single * ho / (ho + 1 * U) * do / kd,
                    per_cycle=[move(1, do, di), move(1, ho, hi)], publish_extent=True)
    d_exit = cycle(rate=_single * hi / (hi + 1 * U) * di / kd,
                   per_cycle=[move(1, di, do), move(1, hi, ho)], publish_extent=True)
    ketone_entry = cycle(rate=_single * ho / (ho + 1 * U) * ko / kk,
                         per_cycle=[move(1, ko, ki), move(1, ho, hi)], publish_extent=True)
    ketone_exit = cycle(rate=_single * hi / (hi + 1 * U) * ki / kk,
                        per_cycle=[move(1, ki, ko), move(1, hi, ho)], publish_extent=True)
    pyruvate_entry = cycle(rate=_single * ho / (ho + 1 * U) * po / kp,
                           per_cycle=[move(1, po, pi), move(1, ho, hi)], publish_extent=True)
    pyruvate_exit = cycle(rate=_single * hi / (hi + 1 * U) * pi / kp,
                          per_cycle=[move(1, pi, po), move(1, hi, ho)], publish_extent=True)
    release = cycle(rate=2 * pair_rate * active * _free * hi / (hi + 1 * U) * _mono / _in,
                    per_cycle=[move(1, si, so), move(2, hi, ho)], publish_extent=True)
    lactate_for_formate = cycle(rate=_scale * li / (1 * U) * fo / kf,
                                per_cycle=[move(1, li, lo), move(1, fo, fi)], publish_extent=True)
    formate_for_lactate = cycle(rate=_scale * fi / kf * lo / (1 * U),
                                per_cycle=[move(1, fi, fo), move(1, lo, li)], publish_extent=True)
    return_beta = cycle(rate=_scale * ri / kr * xo / kx,
                        per_cycle=[move(1, ri, ro), move(1, xo, xi)], publish_extent=True)
    take_beta = cycle(rate=_scale * ro / kr * xi / kx,
                      per_cycle=[move(1, ro, ri), move(1, xi, xo)], publish_extent=True)
    give_alpha = cycle(rate=_scale * xi / kx * ko / kk,
                       per_cycle=[move(1, xi, xo), move(1, ko, ki)], publish_extent=True)
    take_alpha = cycle(rate=_scale * xo / kx * ki / kk,
                       per_cycle=[move(1, xo, xi), move(1, ki, ko)], publish_extent=True)
    give_butyrate = cycle(rate=_scale * bi / kb * fo / kf,
                          per_cycle=[move(1, bi, bo), move(1, fo, fi)], publish_extent=True)
    take_butyrate = cycle(rate=_scale * bo / kb * fi / kf,
                          per_cycle=[move(1, bo, bi), move(1, fi, fo)], publish_extent=True)
    give_formate = cycle(rate=_scale * fi / kf * po / kp,
                         per_cycle=[move(1, fi, fo), move(1, po, pi)], publish_extent=True)
    take_formate = cycle(rate=_scale * fo / kf * pi / kp,
                         per_cycle=[move(1, fo, fi), move(1, pi, po)], publish_extent=True)
    take_pyruvate = cycle(rate=_scale * ai / ka * po / kp,
                          per_cycle=[move(1, ai, ao), move(1, po, pi)], publish_extent=True)
    give_pyruvate = cycle(rate=_scale * ao / ka * pi / kp,
                          per_cycle=[move(1, ao, ai), move(1, pi, po)], publish_extent=True)
    take_ketone = cycle(rate=_scale * ai / ka * ko / kk,
                        per_cycle=[move(1, ai, ao), move(1, ko, ki)], publish_extent=True)
    give_ketone = cycle(rate=_scale * ao / ka * ki / kk,
                        per_cycle=[move(1, ao, ai), move(1, ki, ko)], publish_extent=True)
    export_acetate = cycle(rate=_scale * ai / ka * fo / kf,
                           per_cycle=[move(1, ai, ao), move(1, fo, fi)], publish_extent=True)
    import_acetate = cycle(rate=_scale * ao / ka * fi / kf,
                           per_cycle=[move(1, ao, ai), move(1, fi, fo)], publish_extent=True)


d_out = cell.stock(cytosol, "d_lactate_outside", U)
alpha_out = cell.stock(cytosol, "s_2_hydroxybutyrate_outside", U)
butyrate = cell.stock(cytosol, "butyrate", U)
but_out = cell.stock(cytosol, "butyrate_outside", U)
succ_out = cell.stock(cytosol, "succinate_outside", U)
ac_out = cell.stock(cytosol, "acetate_outside", U)
form_out = cell.stock(cytosol, "formate_outside", U)
ket_out = cell.stock(cytosol, "acetoacetate_outside", U)
phenyl_out = cell.stock(cytosol, "phenylpyruvate_outside", U)
bhb_out = cell.stock(cytosol, "r_3_hydroxybutyrate_outside", U)
route = PairedTrips(active=mct.active, li=mct.lactate, lo=mct.outside, hi=mct.h_in, ho=mct.h_out,
                    ai=acetate, ao=ac_out, fi=formate, fo=form_out, ki=acetoacetate, ko=ket_out,
                    pi=pyruvate, po=pyr_out, si=succinate, so=succ_out, bi=butyrate, bo=but_out,
                    xi=hydroxy, xo=alpha_out, di=d_lactate, do=d_out,
                    aromatic=phenylpyruvate, bath=phenyl_out, ri=bhb, ro=bhb_out)
parts: tuple[Component, ...] = (
    NeutralAcidTransfer(cyt=butyrate, matrix=matrix_butyrate).named("matrix_butyrate_transfer"),
    # l03_acsm1 allocates matrix butyrate across both ligases and return.
    Access(pool=bhb_out).named("external_r_3_hydroxybutyrate_access"),
    Access(pool=alpha_out).named("external_alpha_hydroxybutyrate_access"),
    Access(pool=bhb).named("cytosolic_r_3_hydroxybutyrate_access"),
    Access(pool=phenylpyruvate).named("cytosolic_phenylpyruvate_access"),
    Access(pool=but_out).named("external_butyrate_access"),
    Access(pool=butyrate).named("cytosolic_butyrate_access"),
    route, Access(pool=succinate).named("cytosolic_succinate_access"),
    Access(pool=ket_out).named("external_acetoacetate_access"),
    Access(pool=hydroxy).named("cytosolic_alpha_hydroxybutyrate_access"),
    Access(pool=ac_out).named("external_acetate_access"),
    Access(pool=form_out).named("external_formate_access"),
)
start: dict[Stock, Quantity] = {bhb_out: 0 * U, phenyl_out: 0 * U, d_out: 0 * U, alpha_out: 0 * U, butyrate: 0 * U, but_out: 0 * U, succ_out: 0 * U, ac_out: 0 * U, form_out: 0 * U, ket_out: 0 * U}
