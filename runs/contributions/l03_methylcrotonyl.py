"""Human-GEM MAR03772. Use existing matrix GLYAT and retain
both directions at the illustrative isovaleryl coefficients.
Human MCCC1 Q96RQ3 and MCCC2 form the competing biotin-dependent
carboxylase. Its (2E) product supplies AUH and then HMGCL.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_glyat import GlycineConjugation, active, coa, glycine
from runs.contributions.l06_auh import precursor
from runs.contributions.l08_ivd import methylcrotonyl
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_propionyl import bicarbonate
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MethylcrotonylCarboxylation(Component):
    source = (
        "Q96RQ3. Count biotinylated alpha sites paired with beta "
        "in assembled enzyme. Lump the two half reactions, using "
        "PC-like 1 U ATP midpoint, unit substrate midpoints and "
        "assumed maximum 1/T. Buffer Mg and protons."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # MCCC2 Q9HCC0, human apparent Km 74 uM for 3-methylcrotonyl-CoA, PMID 17360195.
    # Assume 10 micromolar per U for 3_methylcrotonyl_coa. Replace the assumed midpoint and retain the limiting rate.
    apparent_mccc2_acceptor = parameter(7.4 * U, within=(1e-8, 100000))
    # MCCC2 Q9HCC0, human apparent Km 45 uM for ATP, PMID 17360195.
    # Assume 1000 micromolar per U for atp. Replace the assumed midpoint and retain the limiting rate.
    apparent_mccc2_atp = parameter(0.045 * U, within=(1e-8, 100000))
    fix = cycle(rate=turnover * sites * atp / (apparent_mccc2_atp + atp) * donor / (1 * U + donor) * acceptor / (apparent_mccc2_acceptor + acceptor),
                per_cycle=[spend(1, donor), move(1, acceptor, product),
                           move(1, atp, adp), form(1, pi)], publish_extent=True)


conjugate = cell.stock(matrix, "3_methylcrotonoylglycine", U)
sites = cell.stock(matrix, "active_mccc1_mccc2_sites", U)
parts: tuple[Component, ...] = (
    GlycineConjugation(enzyme=active, ester=methylcrotonyl, amino=glycine, conjugate=conjugate,
                       free=coa).named("glyat_methylcrotonyl"),
    MethylcrotonylCarboxylation(sites=sites, donor=bicarbonate, acceptor=methylcrotonyl,
                               product=precursor, atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=methylcrotonyl).named("methylcrotonyl_access"),
    # Non-dividing hepatocyte half-lives, PMID 29449567, 10 min per T.
    # MCCC1 135.682 and 143.344 h (row 2583), MCCC2 237.77 and 240.522 h
    # (row 2584). Retire assembled sites with the shorter-lived alpha chain.
    # The matching effective synthesis of already-biotinylated sites is
    # gone: R-HSA-2993799 makes HLCS the only route to a biotinylated
    # MCCC1 carrier domain, so sites now arrive through the l08_mcc_assembly
    # dodecamer and the l03_hlcs_mcc transfer. Keeping both would supply
    # this pool twice and leave that transfer unable to change anything.
    degradation(sites, 0.693147 / (139.513 * 6 * T), source="Measured hepatocyte MCCC1 half-life, PMID 29449567 row 2583."),
)
# Each C5 unit from IVD stays free, enters conjugate or consumes
# one bicarbonate to enter the C6 branch. Only conjugation frees CoA.
start: dict[Stock, Quantity] = {conjugate: 0 * U, sites: 1 * U}
