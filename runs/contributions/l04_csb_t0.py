"""R-HSA-427404, mouse inference to human rDNA. TTF-I can recruit
CSB dimer, G9a and NuRD in place of NoRC. Restrict to the existing
optional promoter cohort. Compare increasing CSB at matched T0 and
guide supply for NoRC docking, free EHMT2 and 47S production.
Each recruited site reserves one unit of each partner until escape
or remodeling. R-HSA-427336 assigns four SAM per transcribed-region
nucleosome. Model two initially free gene-body tails distinct from
the already marked promoter. Assume methylation licenses exposure,
then return both marks to shared KDM and CBX3 access. The licensed
state holds the complex through any ATP shortage. No
assumption that NuRD activates other loci.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_norc_t0 as t0, l07_bwich as bwich, l07_ehmt1 as writer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus, nurd
from runs.protein_turnover import degradation, synthesis


class T0Activation(Component):
    source = (
        "R-HSA-427404. Assume cooperative capture at the unit NoRC "
        "rate and same off rate. Borrow B-WICH opening at unit enzyme "
        "and one ATP equivalent per exposure with rapid exchange."
    )
    promoter: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    g9a: Stock = reads_amount(U)
    complex_free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * U * U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    shift = parameter(0.4 / (U * T), nonnegative=True)
    bind = cycle(rate=on_rate * promoter * dimer * g9a * complex_free,
                 per_cycle=[move(1, promoter, recruited), spend(1, dimer),
                            spend(1, g9a), spend(1, complex_free)])
    abort = cycle(rate=off_rate * recruited,
                  per_cycle=[move(1, recruited, promoter), form(1, dimer),
                             form(1, g9a), form(1, complex_free)])
    # Borrow 0.5 transfers/T and 1 U half responses from GLP-G9a.
    # Four serial transfers lumped into one turnover, no free intermediates.
    turnover = parameter(0.125 / T, nonnegative=True)
    methylate = cycle(rate=turnover * recruited * (donor / (1 * U + donor))
                      * (unmarked / (1 * U + unmarked)),
                      per_cycle=[move(1, recruited, licensed), move(4, donor, spent),
                                 spend(2, unmarked)], publish_extent=True)
    expose = cycle(rate=shift * licensed * atp,
                   per_cycle=[move(1, licensed, ready), form(2, marked), form(1, dimer),
                              form(1, g9a), form(1, complex_free),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


csb = cell.stock(nucleus, "active_ercc6_dimer", U)
held = cell.stock(nucleus, "ttf1_t0_csb_g9a_nurd", U)
licensed = cell.stock(nucleus, "ttf1_csb_g9a_nurd_body_me2_pair", U)
parts: tuple[Component, ...] = (
    synthesis(csb, 0.05 * U / T, source="Assume assembled dimer delivery matching EHMT2 input in units/T."),
    degradation(csb, 0.1 / T, source="Assume 10 T free lifetime as for EHMT2."),
    Access(pool=csb).named("csb_access"),
    Access(pool=t0.site).named("rdna_t0_access"),
    Access(pool=held).named("rdna_csb_access"),
    T0Activation(promoter=t0.site, dimer=csb, g9a=writer.g9a, complex_free=nurd,
                 recruited=held, licensed=licensed, unmarked=writer.k9_free,
                 marked=writer.me2, donor=writer.sam, spent=writer.sah,
                 ready=bwich.sl1_ready, atp=bwich.atp_c,
                 adp=bwich.adp_c, pi=bwich.phosphate_c),
)
start: dict[Stock, Quantity] = {csb: 0.5 * U, held: 0 * U, licensed: 0 * U}

