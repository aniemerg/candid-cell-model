"""P62304/P62308, PMID 18984161, PMC1410806. Represent
one E/F/G trimer with no obligatory binary intermediate. Supply
free subunits instead of matching preallocated SmE/G units in
l06_snrpf. Do not duplicate partners in l03_snrpe sets. Compare
SmG pulses at matched free SmE and SmF for U1 preparation, U4
five-Sm capture and residual SmE reaching the U5 pathway.
Each assembly consumes one of each protein, retained in snRNPs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_snrpe as e, l06_snrpf as f
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmTrimer(Component):
    source = "Assume rapid intermediate exchange and 1 T assembly at unit partners as in PrepareSm."
    sme: Stock = reads_amount(U)
    smf: Stock = reads_amount(U)
    smg: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=capture * sme * smf * smg,
                     per_cycle=[spend(1, sme), spend(1, smf), spend(1, smg), form(1, product)],
                     publish_extent=True)


smg = cell.stock(cytosol, "free_snrpg", U)
parts: tuple[Component, ...] = (
    Access(pool=e.sme).named("sm_e_access"),
    Access(pool=f.free).named("sm_f_access"),
    Access(pool=smg).named("sm_g_access"),
    SmTrimer(sme=e.sme, smf=f.free, smg=smg, product=f.trimer),
    synthesis(smg, 0 * U / T, source="Optional free SmG pulse as for SmF."),
    degradation(smg, 0.05 / T, source="Borrow SmF lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {smg: 0 * U}
