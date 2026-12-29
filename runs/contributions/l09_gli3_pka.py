"""PKA primes SUFU-held GLI3 and takes it off the activator route.

Reactome R-HSA-5610720 (release 99, ciliary base): PKA catalytic
subunit turns GLI3:SUFU and six ATP into p6S-GLI3:SUFU and six ADP.
Up to six C-terminal sites are marked. They prime CK1 and GSK3,
and the further modified protein is cut by the ubiquitin-proteasome
system to the truncated repressor (PMID 16371461, PMID 16705181,
PMID 20154143). No rate is given by these.

Enzyme and form: the active PKA C-alpha equivalents of l03_pkig
stand in for the PRKACA, PRKACB and PRKACG set. The substrate is
the SUFU-held full-length GLI3 (P10071) of l12_gli3_ift, a cytosolic
stock taken to sample the ciliary base. Six ATP are debited per
primed chain, Reactome's count. The kinase is read, not consumed.

What distinguishes the primed form: it no longer boards the ciliary
train that l12_gli3_ift launches toward the activator. PMID 24373970
(cultured mouse cells, GLI2 and GLI3 site mutants) found that the
phosphorylated PKA cluster blocks activator formation and favours
the repressor. The primed stock exported here is the substrate for
the CK1, GSK3 and beta-TrCP steps, which are not built in this file.
Until they are, primed GLI3 keeps its SUFU and accumulates. No
phosphatase is assigned, so priming is not reversed over a pulse.

Silent without cAMP-activated PKA, SUFU and a GLI3 pulse. Active SMO
holding PKA in l12_gpr161 lowers the kinase read here. Compare
GLI3-CBP occupancy and GLI1 message at equal GLI3 and SUFU across
cAMP inputs. Add the primed stock to the GLI3 and SUFU balances.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka, adp_c, atp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gli3_ift import basal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SufuHeldGli3Priming(Component):
    source = (
        "R-HSA-5610720 stoichiometry, six ATP per chain. Assumed "
        "0.25/(U U T) at unit kinase and ATP, borrowed from the PLN "
        "Ser16 transfer by the same kinase pool in l03_pkig. Six "
        "sequential transfers are lumped into one limiting encounter, "
        "so partly marked chains are not resolved."
    )
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activity * kinase * held * atp,
                  per_cycle=[move(1, held, primed), move(6, atp, adp)], publish_extent=True)


primed = cell.stock(cytosol, "sufu_gli3_p6", U)
parts: tuple[Component, ...] = (
    SufuHeldGli3Priming(kinase=pka, held=basal, primed=primed, atp=atp_c,
                        adp=adp_c).named("l09_gli3_pka_priming"),
    # Published by the owner for the later kinase and ligase steps to share.
    Access(pool=primed).named("l09_sufu_gli3_p6_access"),
)
start: dict[Stock, Quantity] = {primed: 0 * U}
