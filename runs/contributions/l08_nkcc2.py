"""Optional human thick ascending limb episode, Q13621 RHEA:72395.
Use the TAL topology in CJASN 9:1974–1986 (2014), Fig 1, including
apical K recycling. A finite tubular aliquot differs from the existing
serosal bath for Na/K ATPase and KCC4. Compare entry minus reversal
and pump turnover with equal initial tubular ions and varying ROMK.

Assume equal effective volumes as for NKCC1. Tubular changes from
this pair are -J Na, -2J chloride, and -J + net ROMK efflux K. Shared
cytosol receives the opposite increments. No transepithelial voltage
or paracellular flux prediction.

OPM-Q9UEW8-Q13621. PMID 21321328 supports direct phosphorylation
by active SPAK, with OSR1 an alternative. Select the Thr105 step
on Ser130-marked surface protomers. Short episode without
dephosphorylation. Assume the original fully active pool carries
that mark. Compare ROMK flux and WNK4 chloride feedback at equal
total protomers with and without active SPAK. Count one ATP to
ADP per new marked protomer and include retired marks.

OPM-P54646-Q13621. PMID 17341212 mapped AMPK action to
Ser126 in the rodent system. PMC3114804 supports corresponding
human Ser130 function. Assume PRKAA2 catalysis within the optional
alpha2-beta1-gamma3 trimer, without inferring native renal isoform
usage. Supply either singly marked cohort. Both gain full activity
upon the second phosphate transfer, in either order. Omit the
doubly unmarked state. At fixed Thr105-only input compare tubular
Na depletion and pump demand with and without active trimer.
"""
from runs.contributions.l10_alpha2 import active as trimer
from runs.contributions.l08_wnk3 import kinase, atp_c, adp_c
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, flow, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l10_nak import potassium_in, sodium_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PotassiumReturn(Component):
    source = (
        "P48048 RHEA:29463. PMC7968143, Kir1.1 gating by internal "
        "protons and PIP2. Assume rapid occupancy without ligand depletion "
        "and 1 U midpoints. Use equal volumes, clamped Vm and positive "
        "parts of the K driving difference as for Kir4.1. Assume "
        "exp(-F Vm/RT)=2 and weak rectification, with half the inward "
        "permeability for outward flux."
    )
    channel: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    tubular: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    bias = parameter(2, within=(0.001, 1000))
    permeability = parameter(0.4 / (U * T), nonnegative=True)
    _open = channel * lipid / (1 * U + lipid) / (1 + protons / (1 * U))
    _rate = permeability * _open
    recycle = flow(source=internal, target=tubular,
                   rate=0.5 * _rate * downhill.of(internal, bias * tubular), publish_total=True)
    inward = flow(source=tubular, target=internal,
                  rate=_rate * downhill.of(bias * tubular, internal), publish_total=True)


class ApicalLoading(Component):
    source = (
        "Use symmetric fully loaded l08_nkcc1 rates. Individual Thr105 or Ser130 "
        "substitution reduced transport 30–40% (PMC3114804). Use the "
        "midpoint as a proxy for fractional activity lost before marking, "
        "not a measured unphosphorylated turnover."
    )
    basal: Stock = reads_amount(U)
    thr_only: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _external = (no / (3 * U)) * (ko / (2 * U)) * (co / (3 * U)) * (co / (3 * U))
    _internal = (ni / (3 * U)) * (ki / (2 * U)) * (ci / (3 * U)) * (ci / (3 * U))
    residual = parameter(0.65, within=(0, 1))
    _rate = turnover * (active + residual * (basal + thr_only)) / (1 + _external + _internal)
    entry = cycle(rate=_rate * _external,
                  per_cycle=[move(1, no, ni), move(1, ko, ki), move(2, co, ci)], publish_extent=True)
    reversal = cycle(rate=_rate * _internal,
                     per_cycle=[move(1, ni, no), move(1, ki, ko), move(2, ci, co)], publish_extent=True)


class SpakMark(Component):
    source = (
        "Assume rapid SPAK docking and one dilute phosphate transfer at "
        "the illustrative l08_wnk4 priming scale. Buffer Mg and protons."
    )
    spak: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=activity * spak * basal * donor,
        per_cycle=[move(1, basal, marked), move(1, donor, spent)], publish_extent=True,
    )


class AmpkMark(Component):
    source = (
        "Borrow l05_ampk_eef2k 0.4/(U² T) basal phosphorylation "
        "with no direct AMP boost on gamma3. Buffer Mg and protons."
    )
    enzyme: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * single * donor,
                 per_cycle=[move(1, single, double), move(1, donor, spent)], publish_extent=True)


thr_only = cell.stock(cytosol, "tal_nkcc2_thr105_only", U)
basal = cell.stock(cytosol, "tal_nkcc2_unmarked_thr105", U)
nkcc2, romk, na, k, cl = (
    cell.stock(cytosol, name, U) for name in (
        "apical_nkcc2", "apical_romk_tetramers", "tal_lumen_na", "tal_lumen_k", "tal_lumen_cl",
    )
)
# Borrow the symmetric fully loaded NKCC1 law, without isoform-specific calibration.
route = ApicalLoading(basal=basal, thr_only=thr_only, active=nkcc2, no=na, ni=sodium_in, ko=k, ki=potassium_in,
                        co=cl, ci=chloride_in).named("nkcc2")
parts: tuple[Component, ...] = (
    AmpkMark(enzyme=trimer, single=thr_only, double=nkcc2, donor=atp_c, spent=adp_c),
    Access(pool=thr_only).named("tal_thr105_nkcc2_access"),
    SpakMark(spak=kinase, basal=basal, marked=nkcc2, donor=atp_c, spent=adp_c),
    Access(pool=basal).named("tal_basal_nkcc2_access"),
    route, Access(pool=k).named("tal_luminal_potassium_access"),
    PotassiumReturn(channel=romk, internal=potassium_in, tubular=k, protons=h_in, lipid=pip2),
    *(synthesis(p, 0 * U / T, source="Optional active surface pulse.") for p in (nkcc2, romk, basal, thr_only)),
    *(degradation(p, 0.1 / T, source="Borrow NKCC1 surface residence.") for p in (nkcc2, romk, basal, thr_only)),
)
start: dict[Stock, Quantity] = {thr_only: 0 * U, basal: 0 * U, nkcc2: 0 * U, romk: 0 * U, na: 3 * U, k: 0.5 * U, cl: 3.5 * U}
