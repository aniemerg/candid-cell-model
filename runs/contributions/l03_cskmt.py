"""A8MUP2 RHEA:55544 PMID 28887308. PMC5663892 reports inhibition
of human METTL12-dependent CS methylation by oxaloacetate and SAH,
and lower CS activity after in vitro methylation. Follow one Lys395
per CS site equivalent. Use an initially unmarked accessible cohort
and follow replacement of modified sites by new unmarked sites.
PMC5663892 Fig. 7A reports about 30% activity reduction after
in vitro methylation of recombinant CS. Assume that contrast at
full trimethylation and interpolate the two partial occupancies.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_pdk4 import cs, oxaloacetate, acetyl_coa, citrate, coa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CitrateMarking(Component):
    source = (
        "Assume equal dilute methylation rates at all three stages "
        "and independent inhibition with 1 U midpoints. Use the "
        "l03_pdk4 condensation coefficient with illustrative 10% "
        "decrements per mark. No calibration to cellular CS activity."
    )
    writer: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    _rate = transfer * writer * donor * (1 * U) / (1 * U + oaa) * (1 * U) / (1 * U + spent)
    first = cycle(rate=_rate * bare, per_cycle=[move(1, bare, mono), move(1, donor, spent)])
    second = cycle(rate=_rate * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)])
    third = cycle(rate=_rate * di, per_cycle=[move(1, di, tri), move(1, donor, spent)])
    condense = cycle(
        rate=activity * (0.9 * mono + 0.8 * di + 0.7 * tri) * oaa * acetyl,
        per_cycle=[spend(1, oaa), spend(1, acetyl), form(1, free), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_cskmt", U)
mono, di, tri = (cell.stock(matrix, f"citrate_synthase_k395_me{i}", U) for i in (1, 2, 3))
route = CitrateMarking(writer=active, bare=cs, mono=mono, di=di, tri=tri, donor=sam, spent=sah,
                       oaa=oxaloacetate, acetyl=acetyl_coa, free=coa, product=citrate)
# Mathieson PMID 29449567, Data 2 row 1044. Mean of 95.165 and
# 95.078 h in nondividing primary hepatocytes, assuming equal loss
# across methylation states. Use the CPT2 local mapping of 10 min/T.
loss = 0.693147 / (95.1215 * 6 * T)
# CSKMT (UniProt A8MUP2, RHEA:55544) supplies the matrix pool read by CitrateMarking.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Allow one further maturation
# delay after cleavage. Assume one available site per mature chain, with any partners
# permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "CSKMT", active, 0.05 * U / T,
    source='Assume unit imported activity.',
    route="matrix_folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    # CS supply moved to the cytosolic precursor of l03_cs_import, which
    # delivers unmarked enzyme here through TOM, TIM23 and MPP.
    *(degradation(site, loss, source="Use total hepatocyte CS half-life for each K395 state.")
      for site in (cs, mono, di, tri)),
    *(Access(pool=site).named(f"cs_k395_me{i}_access") for i, site in enumerate((cs, mono, di))),
    route, *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow PDK4 mean lifetime."),
)
# Sum all four CS states with replacement and losses. Count 1/2/3
# methyl groups on retained and retired mono/di/tri sites for SAM use.
start: dict[Stock, Quantity] = {active: 1 * U, mono: 0 * U, di: 0 * U, tri: 0 * U}
start.update(expression_birth.start)
