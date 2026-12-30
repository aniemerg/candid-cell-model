"""A closed pulse of Sec-specific seryl-tRNA draws on cytosolic ATP.

R03 Q8IV42 GO:0043915, RHEA:25037 (IEA, ISS). Mouse recombinant
PSTK biochemistry (PMID 15317934) supports phosphorylation of the
dedicated seryl-tRNA(Sec) species. Borrow that substrate choice, keeping
ordinary serine tRNAs and initiator tRNA separate. Assume the active
human pool is cytosolic. The product is still a precursor to Sec-tRNA.

Start with 0.05 U already charged, deliberately small relative to 1 U
initial ATP. Assume first-order dependence on each reactant at low
occupancy and a 1 T substrate conversion time at unit ATP and enzyme,
like other illustrative tRNA processing. Assume slower enzyme renewal.
No charging, substrate replacement or downstream selenium transfer here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecPhosphorylation(Component):
    source = "Q8IV42. Transfer one phosphate per charged tRNA and retain active PSTK."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * substrate * atp,
        per_cycle=[spend(1, substrate), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


pstk = cell.stock(cytosol, "active_pstk", U)
seryl = cell.stock(cytosol, "seryl_trna_sec", U)
phosphoseryl = cell.stock(cytosol, "phosphoseryl_trna_sec", U)
kinase = SecPhosphorylation(
    enzyme=pstk, substrate=seryl, product=phosphoseryl, atp=energy.atp_c, adp=energy.adp_c,
)
parts: tuple[Component, ...] = (
    kinase,
    synthesis(pstk, 0.1 * U / T, source="Assumed supply of mature PSTK at initial balance."),
    degradation(pstk, 0.1 / T, source="Assumed 10 T mean lifetime of PSTK."),
)
start: dict[Stock, Quantity] = {pstk: 1 * U, seryl: 0.05 * U, phosphoseryl: 0 * U}


# PSTK (UniProt Q8IV42, RHEA:25037) supplies the cytosol pool read by SecPhosphorylation.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PSTK", pstk, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
