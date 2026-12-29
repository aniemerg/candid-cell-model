"""Rho kinase partitions endophilin A1 between CIN85 and a TGN pulse.

PMID 16164598 supports T14 modification and reduced CIN85 binding
in EGFR endocytosis. Select ROCK2 downstream of RhoA and approximate
the phosphomimetic result by exclusion of marked SH3GL2 from CIN85.
Supply optional available CIN85 sites, one per endophilin unit, without
assuming receptor stoichiometry. No independent EGFR scission flux.
Retain full TGN access for phosphorylated protein. Redistribution
between these pools is conditional on rapid cytosolic exchange.

At equal CIN85 sites and SH3GL2 vary RhoA-GTP. Less capture can
free more endophilin for DNM2-dependent TGN scission. Count one
SH3GL2 and motor per neck, one CIN85 per held, one ATP and one
retained phosphate per T14 transfer. Both neck states retain the
same cargo and hydrolyze the same GTP budgets. Ignore dephosphorylation
over this pulse, retiring phosphate on free protein loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l09_ap1_uncoat as t
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EndophilinMark(Component):
    source = "PMID 16164598. Borrow CRMP2 ROCK2 1 U RhoA midpoint and 1/(U² T) saturated scale."
    rho: Stock = reads_amount(U)
    rock: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=k * rock * client * atp * rho / (1 * U + rho),
                 per_cycle=[move(1, client, product), move(1, atp, adp)], publish_extent=True)


cin85, held, marked, neck = (
    cell.stock(cytosol, key, U) for key in
    ("available_cin85_sites", "cin85_sh3gl2", "sh3gl2_pt14", "dnm2_gtp_sh3gl2_pt14_neck")
)
parts: tuple[Component, ...] = (
    NucleosomeContact(reader=t.sh3gl2, free=cin85, bound=held).named("cin85_endophilin"),
    EndophilinMark(rho=signal, rock=kinase, client=t.sh3gl2, product=marked, atp=t.atp_c, adp=t.adp_c),
    t.Access(pool=t.budded).named("endophilin_ap1_bud_access"),
    t.Access(pool=marked).named("sh3gl2_pt14_access"),
    t.TgnScission(bud=t.budded, arf_gdp=t.inactive, motor=t.motor, endophilin=marked, neck=neck,
                  detached=t.vesicle, idle=t.idle, gdp=t.gdp, pi=t.phosphate_c).named("ap1_pt14_scission"),
    degradation(marked, 0.05 / T, source="Retain 20 T free endophilin lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cin85, held, marked, neck)}
