"""UPB-P10071-Q8WTS6. SETD7 methylates the nuclear GLI3 activator.

PMID 27146893 (Fu et al. 2016, eLife 5:e15690; mammalian cells with
Sonic Hedgehog stimulation). Set7 methylates full-length Gli3 at K436
and K595 after pathway activation. The marks raise Gli3 stability and
DNA binding and strengthen pathway output. PMID 11779497 and
PMID 11850410 describe the enzyme on histone H3 and are not used.

The state that matters is the full-length activator after ciliary
release, here nuclear phospho-GLI3 from l12_stk36. Active nuclear SETD7
from l02_setd7 writes both marks with nuclear SAM. The responding
substrate is GLI3, and its target is the GLI1 promoter of l01_gli3.
Methylated GLI3 follows the same CBP and promoter steps and stays on
the promoter longer, so GLI1 message supply rises for the same GLI3.

Conditional on the Hedgehog pulse that supplies nuclear phospho-GLI3.
Compare GLI1 message and SAM use as active SETD7 varies at matched GLI3.
Stability is not represented: nuclear GLI3 has no loss here to slow.
No demethylase is modeled. Marks persist through the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.acetylation import crebbp
from runs.contributions import transcription as tx
from runs.contributions.l01_gli3 import GliMessage, message, site
from runs.contributions.l02_setd7 import active
from runs.contributions.l07_kmt2a import sah, sam
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_stk36 import nuclear
from runs.nuclear_inventory import cell, nucleus


class Gli3Methylation(Component):
    source = (
        "PMID 27146893, qualitative. No kinetic constants for GLI3 were "
        "found. Borrow the l02_setd7 TAF10 scale: 0.6/(U T) with a 1 U "
        "substrate half scale, linear in SAM. Lump K436 and K595 into one "
        "limiting encounter that uses two SAM. Only free nuclear GLI3 is "
        "modified. The fixed activity absorbs SAM affinity and the order "
        "of the two transfers. SETD7 is read and retained. Borrow CBP "
        "capture 1/(U T) and 2 T residence from l12_stk36 and promoter "
        "binding 1/(U T) from l01_gli3. Assume stronger DNA binding as a "
        "doubled promoter residence, 4 T instead of 2 T, with unchanged "
        "association, as l02_setd7 does for methylated TAF10."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    activity = parameter(0.6 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    slow = parameter(0.25 / T, nonnegative=True)
    modify = cycle(rate=activity * enzyme * donor * substrate / (half + substrate),
                   per_cycle=[move(2, donor, spent), move(1, substrate, methyl)],
                   publish_extent=True)
    coactivate = cycle(rate=capture * methyl * cbp,
                       per_cycle=[move(1, methyl, complexed), spend(1, cbp)])
    detach = cycle(rate=off * complexed,
                   per_cycle=[move(1, complexed, methyl), form(1, cbp)])
    recruit = cycle(rate=bind * complexed * site,
                    per_cycle=[move(1, site, occupied), spend(1, complexed)])
    release = cycle(rate=slow * occupied,
                    per_cycle=[move(1, occupied, site), form(1, complexed)])


methyl = cell.stock(nucleus, "k436_k595_me_phospho_gli3", U)
complexed = cell.stock(nucleus, "k436_k595_me_phospho_gli3_crebbp", U)
occupied = cell.stock(nucleus, "gli1_promoter_me_gli3_crebbp", U)
parts: tuple[Component, ...] = (
    Gli3Methylation(enzyme=active, substrate=nuclear, methyl=methyl, donor=sam, spent=sah,
                    cbp=crebbp, complexed=complexed, site=site,
                    occupied=occupied).named("l12_setd7_gli3_methylation"),
    Access(pool=complexed).named("l12_me_gli3_crebbp_access"),
    GliMessage(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l12_me_gli3_driven_gli1"),
)
# Add the three methylated states to the GLI3 balance, complexed and
# occupied to CBP, and occupied to the GLI1 promoter. Each holds two
# methyl groups and the phosphate from l12_stk36. One GLI1 message,
# decay and translation owner in l07_gli1_sufu.
start: dict[Stock, Quantity] = {methyl: 0 * U, complexed: 0 * U, occupied: 0 * U}
