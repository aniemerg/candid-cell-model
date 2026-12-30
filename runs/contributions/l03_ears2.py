"""Two matrix tRNA cohorts share EARS2, glutamate and the existing ATP pool.

R03 Q5JPH6 rows 466588 and 466593 (IDA). Nagao et al., Table S3,
https://pmc.ncbi.nlm.nih.gov/articles/PMC2752530/ measured recombinant
human mtGluRS with native bovine liver mitochondrial tRNAs. The Gln
carrier had about half the Glu carrier's catalytic efficiency despite
Km values of 1.7 vs 0.27 micromolar. Borrow only the efficiency ratio
for dilute, mature tRNAs. No conversion between U and micromolar.
Glu-tRNA(Gln) awaits transamidation outside this step.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs import expression_sources
from runs.contributions import l03_mrps10 as m, l03_rars2 as arg
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Glutamylation(Component):
    source = (
        "Q5JPH6 GO:0004818 and GO:0050561. Pool activation and transfer. "
        "Borrow the assumed absolute scale of ArgCharging for Glu."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    _common = activity * enzyme * amino * atp
    direct = cycle(
        rate=_common * glu,
        per_cycle=[spend(1, amino), spend(1, atp), spend(1, glu),
                   form(1, amp), form(1, ppi), form(1, loaded)],
        publish_extent=True,
    )
    indirect = cycle(
        rate=_common * gln * 0.5,
        per_cycle=[spend(1, amino), spend(1, atp), spend(1, gln),
                   form(1, amp), form(1, ppi), form(1, intermediate)],
        publish_extent=True,
    )


class GluElongation(Component):
    source = (
        "Q5JPH6 row 466598. Illustrative downstream demand for Glu after "
        "the existing Arg step. Borrow its turnover scale and implicit GTP. "
        "Only Glu-tRNA(Glu) supplies this demand."
    )
    ribosomes: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=turnover * ribosomes * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, free), form(1, product)],
    )


active = cell.stock(matrix, "active_ears2", U)
glutamate = cell.stock(matrix, "glutamate", U)
glu = cell.stock(matrix, "trna_glu", U)
gln = cell.stock(matrix, "trna_gln", U)
loaded = cell.stock(matrix, "glu_trna_glu", U)
intermediate = cell.stock(matrix, "glu_trna_gln", U)
extended = cell.stock(matrix, "glutamate_extended_peptide", U)
charging = Glutamylation(
    enzyme=active, amino=glutamate, atp=atp_m, amp=arg.amp, ppi=arg.ppi,
    glu=glu, gln=gln, loaded=loaded, intermediate=intermediate,
)
elongation = GluElongation(
    ribosomes=m.small, donor=loaded, free=glu, acceptor=arg.extended, product=extended,
)
supply = synthesis(
    active, 0.05 * U / T,
    source="Assume steady replacement of 1 U active matrix EARS2, including import and folding.",
)
loss = degradation(
    active, 0.05 / T,
    source="Borrow the illustrative 20 T lifetime from matrix RARS2 for sensitivity to supply.",
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (supply, loss, charging, elongation,
    SharedDraw(pool=extended).named("mitochondrial_matrix_glutamate_extended_peptide_shared_draw"))
# Matched unit pools for comparison with RARS2. Track an optional glutamate pulse.
start: dict[Stock, Quantity] = {
    active: 1 * U, glutamate: 0 * U, glu: 1 * U, gln: 1 * U,
    loaded: 0 * U, intermediate: 0 * U, extended: 0 * U,
}


# EARS2 (UniProt Q5JPH6, RHEA:18397) supplies the matrix pool read by Glutamylation.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ears2 = measured_lifetime("EARS2", active)
parts = life_ears2.renew(parts)
start.update(life_ears2.start)
expression_birth = expression_sources.replace_supply(
    parts, "EARS2", life_ears2.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
