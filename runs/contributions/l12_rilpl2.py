"""PMID 29125462 and PMC7139218 show phospho-dependent RILPL2
binding and two pThr72-GTP Rab8A on a dimeric recognition domain.
Use active membrane Rab8A and keep l08_lrrk2's GDP substrate out
of this route. Test transient occlusion of the recognized phosphate
from PPM1H. Assume marked cargo unavailable for PKD2 delivery.

At matched Rabin8 and LRRK2 compare receptor delivery as RILPL2
varies. Two Rab8A, two GTP and two marks per occupied dimer. Count
released phosphate on reset. No nucleotide exchange or hydrolysis
while marked. Liver totals do not specify these membrane states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_lrrk2 as k
from runs.contributions.l08_rabin8 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GtpRabMark(k.Rab8Modification):
    source = "Transfer the GDP-cohort phosphorylation scale 1/(U² T) to membrane GTP-Rab8A."


class PhosphoReader(Component):
    source = (
        "Resolve only fully occupied RILPL2. Assume cooperative "
        "loading on a common membrane with two Rab contacts at "
        "unit inputs in 1 T and 2 T residence. Omit MYO5A avidity."
    )
    dimer: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * dimer * marked * marked, publish_extent=True,
                 per_cycle=[spend(1, dimer), spend(2, marked), form(1, occupied)])
    release = cycle(rate=off * occupied,
                    per_cycle=[spend(1, occupied), form(1, dimer), form(2, marked)])


dimer, marked, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_rilpl2_dimer", "rab8a_pt72_gtp", "rilpl2_two_rab8a_pt72_gtp",
))
parts: tuple[Component, ...] = (
    GtpRabMark(kinase=k.enzyme, available=active, modified=marked, donor=k.atp_c, spent=k.adp_c),
    k.Rab35Restoration(enzyme=k.ppm1h, restricted=marked, restored=active,
                       phosphate=k.phosphate_c).named("ppm1h_rab8a_gtp"),
    Access(pool=marked).named("rab8a_pt72_gtp_access"),
    PhosphoReader(dimer=dimer, marked=marked, occupied=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
