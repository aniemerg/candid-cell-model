"""O00168. Optional cardiac ATP1A1:ATP1B1:FXYD1 cohort distinct
from l10_nak FXYD6 pumps. Select phospholemman Ser68 regulation
(PMC4661392). Despa et al., Circ Res 97:252–259 (2005), wild-type
mouse myocytes, apparent internal sodium Km 18.8 to 13.6 mM during
beta-adrenergic stimulation. Borrow the ratio for human alpha1beta1
and attribute the change to phosphorylation. Hold Vmax fixed.

At matched total pumps vary PKIG and compare Na removal, K recovery
and ATP use. One mark per trimer costs one ATP. Count retained or
retired marks separately from hydrolytic phosphate. Three sodium
out and two potassium in per pump cycle. No independent Cl pore.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pkig import active
from runs.contributions.l09_turnover import Access
from runs.contributions import l10_nak as nak
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Phospholemman(Component):
    source = (
        "Borrow PLN marking 0.25/(U² T), neglect reversal during pulse. "
        "Set basal midpoint to reference 3 U Na. Assume Hill slope two "
        "and linear K and ATP response matching 0.1 U/T per unit pump "
        "at 3 U Na, 2 U K and 1 U ATP before phosphorylation."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    turnover = parameter(0.1 / (U * U * T), nonnegative=True)
    midpoint = parameter(3 * U, within=(0.001, 1000))
    ratio = parameter(13.6 / 18.8, within=(0.001, 10))
    _na = ni * ni
    _half = midpoint * midpoint
    _available = basal * _na / (_na + _half) + marked * _na / (_na + ratio * ratio * _half)
    mark = cycle(rate=transfer * kinase * basal * atp,
                 per_cycle=[move(1, basal, marked), move(1, atp, adp)], publish_extent=True)
    pump = cycle(rate=turnover * _available * ko * atp,
                 per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)


basal = cell.stock(cytosol, "surface_atp1a1_atp1b1_fxyd1", U)
marked = cell.stock(cytosol, "surface_atp1a1_atp1b1_fxyd1_ps68", U)
parts: tuple[Component, ...] = (
    Phospholemman(kinase=active, basal=basal, marked=marked, ni=nak.sodium_in, no=nak.sodium_out,
                  ki=nak.potassium_in, ko=nak.potassium_out, atp=nak.atp_c, adp=nak.adp_c, pi=nak.phosphate_c),
    Access(pool=basal).named("fxyd1_pump_access"),
    synthesis(basal, 0 * U / T, source="Optional cardiac surface cohort."),
    *(degradation(p, 0.1 / T, source="Borrow FXYD6 pump lifetime.") for p in (basal, marked)),
)
start: dict[Stock, Quantity] = {basal: 0 * U, marked: 0 * U}
