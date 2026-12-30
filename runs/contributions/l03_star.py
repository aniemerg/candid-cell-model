"""Optional adrenal context. STAR P49675 RHEA:39747 transfers cholesterol.

Assume rapid delivery from accessible ER sterol to the outer membrane
and pregnenolone return to ER HSD3B2. Resolve only STAR-dependent net
transfer to the inner membrane. CYP11A1 P05108 PMID 21636783 consumes
one C27 sterol and produces C21 pregnenolone and C6 4-methylpentanal.
Three oxygenations require three O2 and three NADPH via FDXR and FDX1.
Water and chemical protons buffered. No endocrine release modeled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l03_tmlhe import oxygen
# The FDX1 relay reads FDXR:FADH2, the form that reduces ferredoxin. The
# clients' own NADPH debit stands for its immediate recharge. l06_cyp27a1
# takes the same name from here.
from runs.contributions.l06_fdxr import charged as fdxr
from runs.contributions.l07_trerf1 import rna
from runs.contributions.l11_hsd3b2 import precursor as pregnenolone
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolDelivery(Component):
    source = (
        "Assume rapid precursor import after translation, 1 T nuclear "
        "maturation/export and STAR-mediated delivery at 1/T with unit "
        "surface STAR. Approximate rapid FDX1 shuttling and sequential "
        "CYP11A1 occupancy by independent 1 U midpoint terms. Choose "
        "1/T maximal turnover to resolve membrane accumulation."
    )
    star: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    steroid: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    export = parameter(1 / T, nonnegative=True)
    transport = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    mature = flow(source=transcript, target=message, rate=export * transcript)
    deliver = flow(source=outside, target=inside, rate=transport * star * outside, publish_total=True)
    _relay = reductase / (1 * U + reductase) * carrier / (1 * U + carrier)
    _redox = donor / (1 * U + donor) * oxygen / (1 * U + oxygen)
    cleave = cycle(
        rate=turnover * oxidase * _relay * _redox * inside / (1 * U + inside),
        per_cycle=[spend(1, inside), spend(3, donor), spend(3, oxygen),
                   form(1, steroid), form(1, fragment), form(3, spent)], publish_extent=True,
    )


star = cell.stock(cytosol, "omm_active_star", U)
inside = cell.stock(matrix, "inner_membrane_cholesterol", U)
message = cell.stock(cytosol, "cyp11a1_mrna", U)
engaged = cell.stock(cytosol, "cyp11a1_ribosomes", U)
enzyme = cell.stock(matrix, "active_cyp11a1", U)
fdx1 = cell.stock(matrix, "active_fdx1", U)
fragment = cell.stock(matrix, "four_methylpentanal", U)
translation = tr.Translation(message=message, free=tr.free, engaged=engaged,
                              product=enzyme).named("translate_cyp11a1")
route = SterolDelivery(star=star, outside=cholesterol, inside=inside, transcript=rna,
                       message=message, oxidase=enzyme, reductase=fdxr, carrier=fdx1,
                       donor=nadph, spent=nadp, oxygen=oxygen, steroid=pregnenolone, fragment=fragment)
parts: tuple[Component, ...] = (
    route, translation,
    synthesis(star, 0 * U / T, source="Supply STAR only in a steroidogenic scenario."),
    degradation(star, 1 / T, source="Assume short 1 T outer membrane residence before processing."),
    synthesis(fdx1, 0.05 * U / T, source="Balance unit mature FDX1 stock."),
    degradation(fdx1, 0.05 / T, source="Borrow FDXR 20 T lifetime."),
    degradation(enzyme, 0.05 / T, source="Borrow FDXR 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    star: 0 * U, inside: 0 * U, message: 0 * U, engaged: 0 * U,
    enzyme: 0 * U, fdx1: 1 * U, fragment: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_fdx1 = measured_lifetime("FDX1", fdx1)
parts = life_fdx1.renew(parts)
start.update(life_fdx1.start)
