"""PMID 30631047. Human ARMC10 Ser45 is a direct AMPK target.
Select the mitochondrial cohort, alpha2:beta2:gamma1 and the
single-site slope from MFF. The reported fission phenotype and
association with division machinery motivate an inducible share
of DRP1 cycling. Its kinetic link to pS45 is a hypothesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_mff import MffMark, kinase, docked, amp
from runs.contributions.l03_mff import MuscleMffMark, muscle, beta1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DivisionGtpase(Component):
    source = (
        "DNM1L O00429. Count single GTP turnovers while recruited. "
        "Assume 1/T ceiling per docked equivalent and unit U midpoints "
        "for nucleotide and permissive ARMC10. Omit basal activity, "
        "ring stoichiometry and scission yield. MFF owns release."
    )
    enzyme: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolysis = cycle(
        rate=turnover * enzyme * permissive / (1 * U + permissive) * donor / (1 * U + donor),
        per_cycle=[move(1, donor, spent), form(1, pi)], publish_extent=True,
    )


plain = cell.stock(cytosol, "mitochondrial_armc10", U)
marked = cell.stock(cytosol, "mitochondrial_armc10_ps45", U)
parts: tuple[Component, ...] = (
    MffMark(trimer=kinase, kinase=plain, marked=marked, signal=amp,
            atp=atp_c, adp=adp_c).named("armc10_s45"),
    # OPM-Q9UGI9-Q8N2F6. In muscle assume equal access by
    # alpha2 in the gamma3 trimer. Regulatory gamma3 contributes
    # through active trimer abundance without direct AMP boost.
    MuscleMffMark(trimer=muscle, kinase=plain, marked=marked,
                  atp=atp_c, adp=adp_c).named("muscle_armc10_s45"),
    # OPM-Q9Y478-Q8N2F6. Assume alpha1 in active beta1:gamma2
    # trimers can also transfer to S45. Keep the same AMP gain
    # as for beta1-dependent MFF and share a single free site.
    MffMark(trimer=beta1, kinase=plain, marked=marked, signal=amp,
            atp=atp_c, adp=adp_c).named("beta1_armc10_s45"),
    Access(pool=plain).named("armc10_site_access"),
    DivisionGtpase(enzyme=docked, permissive=marked, donor=gtp, spent=gdp, pi=phosphate_c),
)
# Closed pulse. At equal MFF and AMPK compare GDP with and without
# ARMC10. Its two forms sum to input, with one ATP spent per mark.
start: dict[Stock, Quantity] = {plain: 0 * U, marked: 0 * U}
