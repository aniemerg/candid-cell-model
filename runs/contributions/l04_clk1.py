"""Connect CLK1 splice choice to an optional U1 finishing route.

P49759 RHEA:17989. Ser226 phosphorylation of U1-70K promotes
association with SmB/B', SMN and SRSF1 in human HeLa studies
(PMC8040622). Model an additional competent cohort rather than
making this the sole path. Pool nuclear import of cytosolic Sm
cores with incorporation of one phosphorylated SNRNP70. Reuse
the SNRPA model's core allocation and assume U1A permissive.

At matched CLK1 precursor, U1 RNA and additional 70K pulses compare
SRSF8 promotion with zero promotion. Only full-length message drives
kinase production. Fold nuclear localization into completion and keep
the existing short-interval template lifetime. Follow new U1 available
to the next splice choice. Count engaged ribosomes, and include each
finishing extent in 70K and transferred phosphate totals. CLK1 amount
tracks translation minus loss. No separate synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_srsf8 as choice, translation as tr
from runs.contributions.l01_smn import particle
from runs.contributions.l04_u1 import free_u1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class SeventyKRecruitment(Component):
    source = (
        "PMC8040622. Assume unit ATP and kinase yield 1/T transfer, "
        "rapid nucleotide exchange and SNRPA-like 1/T finishing at "
        "unit marked protein. No reversal in the short pulse."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=activity * kinase * plain * atp,
        per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True,
    )
    finish = cycle(
        rate=capture * marked * core,
        per_cycle=[spend(1, marked), move(1, core, mature)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_clk1", U)
plain = cell.stock(nucleus, "additional_snrnp70", U)
marked = cell.stock(nucleus, "snrnp70_ps226", U)
engaged = cell.stock(cytosol, "clk1_ribosomes", U)
production = tr.Translation(message=choice.full, free=tr.free, engaged=engaged,
                            product=active).named("clk1_translation")
route = SeventyKRecruitment(kinase=active, plain=plain, marked=marked, atp=atp_c,
                            adp=adp_c, core=particle, mature=free_u1)
parts: tuple[Component, ...] = (
    production, route,
    degradation(active, 0.05 / T, source="Borrow SRSF8 20 T effective lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, plain: 0 * U, marked: 0 * U, engaged: 0 * U}
