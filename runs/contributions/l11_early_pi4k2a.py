"""An early endosomal cohort of PI4KIIalpha rewrites early PI into PI4P.

At matched early PI from Sac2 or myotubularin action compare PI4P left
for PI3K-C2gamma and Sac2 with PI3P written by VPS34 and PI recycled
to the surface. The same mature kinase leaves the Golgi cohort, so
compare Golgi PI4P for OSBP as well. Count the kinase once in Golgi
plus early endosomal. Each PI4P costs one early PI and one ATP.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_mcc import early
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pi4k2a import ResidentPiKinase, active as golgi_cohort
from runs.contributions.l11_inpp5f import cleared, internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EndosomalCohort(Component):
    source = (
        "R-HSA-1675974 catalyst set PI4K2A or PI4K2B. Select Q9BTU6. "
        "PMID 11923287 (measured, expressed tagged enzymes): both type "
        "II isoforms raise microsomal PI 4-kinase activity, sit on "
        "early and recycling endosomes and use PI with no detectable "
        "activity on PI monophosphates. Beta activity is significantly "
        "lower, and beta keeps its soluble, surface and Golgi cohorts "
        "in l11_pi4k2b. PMID 16443754 and PMID 18256276 place "
        "PI4KIIalpha on endosomes besides the TGN. Carriers and the "
        "AP-3 sorting motif are not resolved. Assume reversible "
        "redistribution of the mature palmitoylated cohort, 0.1/(U T) "
        "outward per unit l08_mcc Rab5-positive membrane and 0.5/T "
        "return, with 2/T access to the endosomal cohort. Supply stays "
        "with l10_pi4k2a. PMID 35579278 EV2 Tab3 hepatocyte totals "
        "3.28e5 (alpha, row 8613) and 6.27e4 (beta, row 7552) "
        "copies/cell. Ploidy, compartment split and copies/U are "
        "unresolved, so no amount is set from them."
    )
    golgi: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    arrival = parameter(0.1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(local, capacity=ceiling * local, grant=proportional)
    deliver = flow(source=golgi, target=local, rate=arrival * membrane * golgi)
    retrieve = flow(source=local, target=golgi, rate=departure * local)


class EarlyPiFourKinase(ResidentPiKinase):
    source = (
        "Q9BTU6 RHEA:19877 PI + ATP = PI4P + ADP on the l11_inpp5f "
        "early PI, forming the early PI4P shared with Sac2 and "
        "PI3K-C2gamma. Keep the l10_pi4k2a law for the same enzyme, "
        "1/T at unit PI with an assumed 1 U ATP half scale, to be "
        "replaced for both cohorts together. Mg and protons buffered. "
        "The catalyst is retained."
    )


local = cell.stock(cytosol, "early_endosomal_pi4k2a", U)
parts: tuple[Component, ...] = (
    EndosomalCohort(golgi=golgi_cohort, local=local, membrane=early).named("l11_early_pi4k2a_cohort"),
    EarlyPiFourKinase(enzyme=local, lipid=cleared, marked=internal,
                      atp=atp_c, adp=adp_c).named("l11_early_pi4k2a_transfer"),
    degradation(local, 0.1 / T, source="Same 10 T mature lifetime as the Golgi cohort in l10_pi4k2a."),
)
start: dict[Stock, Quantity] = {local: 0 * U}
