"""Q9UL01. Epimerize Golgi chondroitin GlcA to IdoA, taking UST's sites.

R-HSA-2022052. Chondroitin-glucuronate C5-epimerase, EC 5.1.3.19, is the
step that makes a chondroitin chain a dermatan one. This UST-qualified
tracer cohort shares one Golgi DSE pool with the unsulfated sites
feeding the CHST14 branch in l02_dse. Treat the initial site cohorts as
distinct.

Enzyme identity, measured. Maccarana, Olander, Malmstrom, Tiedemann,
Aebersold, Lindahl, Li and Malmstrom 2006, J Biol Chem 281(17):11560-8,
doi:10.1074/jbc.M513373200, PMID 16505484, purified the activity about
43,000-fold from bovine spleen, identified it as SART2, and showed that
transient expression of the cDNA raised epimerase activity 22-fold in
293HEK lysate. Muller, Mizumoto, Suresh and colleagues 2013, Hum Mol
Genet 22(18):3761-72, doi:10.1093/hmg/ddt227, PMID 23704329, report that
loss of DSE function causes musculocontractural Ehlers-Danlos syndrome,
and name the two epimerases DSE and DSEL beside the GalNAc
4-O-sulfotransferase. DSEL is not represented here.

Rates, from the two measured iduronate contents. In the same experiment
the overexpressing cells made chains with 20 percent iduronic acid
disaccharide units against 5 percent in mock-transfected cells. Because
the content rises with the amount of enzyme, the cellular iduronate
fraction cannot be the epimerase's own equilibrium, which would be
independent of it: a chain commits before it equilibrates. Writing
forward and reverse epimerization as f and b per enzyme and site, and
commitment as c per site, the steady ratio of iduronate to glucuronate
sites is f*E/(b*E + c). Taking c as the 0.5/T Golgi dispatch l12_ust
already uses, 5 percent at E = 1 U and 20 percent at E = 22 U give
f = 0.0318/(U T) and b = 0.1045/(U T): the epimerase alone favors
glucuronate about 3.3 to 1, and the enzyme level sets the outcome only
because commitment is faster than equilibration. Measured anchors, with
assumptions that the 22-fold lysate activity scales the enzyme amount
the same way, that commitment is unchanged by overexpression, and that
a disaccharide percentage reads as a site fraction.

What another component sees. The substrate is the prequalified Golgi
GlcA site pool l12_ust owns, under the allocation policy already in that
file, so epimerization and 2-O-sulfation now compete for the same sites:
every site taken here is one UST cannot sulfate and one that does not
leave through its bypass, so 2-O-sulfated chondroitin output falls and
the PAPS pool l02_gal3st1 owns is spared for TPST2, GAL3ST1, CHST7 and
CHST3. The reverse reaction returns sites to that pool, so the two
modules stay coupled in both directions. Iduronate sites leave as a
separate secreted dermatan cohort, kept apart from the chondroitin
exits in l12_ust as this cell keeps 6-O and 4-O products apart.

This tracer uses independent dispatch as a commitment proxy. The
separate unsulfated cohort in l02_dse resolves commitment through
CHST14 and accounts for PAPS use. The processive, block-forming action
reported in PMID 16505484 is not represented either: sites are counted
singly, as in the sulfotransferase modules. Hepatocyte copies per cell
(PMID 35579278) put DSE at 2.6e3 against 1.25e5 BGN and 3.61e4 DCN, two
orders below its core proteins, which supports counting sites rather
than chains; no copies-to-U mapping is made. Implemented and parsed
only, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l02_dse import active
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ust import eligible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UronateEpimerization(Component):
    source = (
        "PMID 16505484 iduronate contents of 5 and 20 percent at a "
        "22-fold difference in epimerase activity, with the 0.5/T "
        "dispatch of l12_ust as the commitment rate, give 0.0318 and "
        "0.1045/(U T) for the two directions. Assume one accessible "
        "site per event, retained enzyme and commitment via dispatch "
        "for this UST-qualified cohort."
    )
    enzyme: Stock = reads_amount(U)
    glucuronate: Stock = reads_amount(U)
    iduronate: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    forward = parameter(0.0318 / (U * T), nonnegative=True)
    back = parameter(0.1045 / (U * T), nonnegative=True)
    dispatch = parameter(0.5 / T, nonnegative=True)
    epimerize = cycle(
        rate=forward * enzyme * glucuronate,
        per_cycle=[move(1, glucuronate, iduronate)], publish_extent=True,
    )
    revert = cycle(
        rate=back * enzyme * iduronate,
        per_cycle=[move(1, iduronate, glucuronate)], publish_extent=True,
    )
    commit = flow(source=iduronate, target=committed, rate=dispatch * iduronate,
                  publish_total=True)


iduronate = golgi_stock("dermatan_idoa_sites")
secreted = cell.stock(cytosol, "secreted_dermatan_idoa", U)
route = UronateEpimerization(
    enzyme=active, glucuronate=eligible, iduronate=iduronate, committed=secreted,
).named("l10_dse_epimerization")
parts: tuple[Component, ...] = (
    route,
    # Two demands draw on the iduronate pool this file owns, so it takes one
    # policy here. Glucuronate keeps the single policy in l12_ust.
    Access(pool=iduronate).named("l10_dse_iduronate_access"),
)
# The eligible site pulse in l12_ust is optional and starts empty, so this
# runs when that pulse is supplied. Compare 2-O-sulfated chondroitin output
# and PAPS use across DSE amounts at a matched pulse.
start: dict[Stock, Quantity] = {iduronate: 0 * U, secreted: 0 * U}
