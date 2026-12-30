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
from runs import expression_sources
from runs.protein_turnover import degradation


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
# SNRPG (UniProt P62308, GO:0005683) supplies the cytosol pool read by SmTrimer.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_snrpg = measured_lifetime("SNRPG", smg)
expression_birth = expression_sources.supply(
    "SNRPG", life_snrpg.arrival, life_snrpg.input(0 * U / T, 0.05 / T),
    source='Optional free SmG pulse as for SmF.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    Access(pool=e.sme).named("sm_e_access"),
    Access(pool=f.free).named("sm_f_access"),
    Access(pool=smg).named("sm_g_access"),
    SmTrimer(sme=e.sme, smf=f.free, smg=smg, product=f.trimer),
    *expression_birth.parts,
    life_snrpg.retire(0.05 / T, source="Borrow SmF lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {smg: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *life_snrpg.acquisition)
start.update(life_snrpg.start)
