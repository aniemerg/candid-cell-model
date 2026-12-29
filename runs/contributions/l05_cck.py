"""P06307 CCK. Released hormone reaches the CCK1 receptor as well as CCKBR.

The cell had three unconnected pieces: sulfated proCCK packaged into
vesicles (l05_tpst1), ILDR1-triggered release of CCK loads
(l08_ildr1), and an outside CCK cohort on the CCK2 receptor CCKBR
(l01_cckbr). Two things are added.

Released loads become outside CCK. l05_tpst1 defines one vesicle load
U as one cohort U of peptide, so the transfer is one for one. This
gives the secreted cargo an extracellular action, which l08_ildr1 left
open. It moves only when a CCK cohort has been loaded and released.

Recruited partner: the CCK1 receptor CCKAR, the receptor of gall
bladder smooth muscle and pancreatic acinar cells behind the function
lead. GO:0051428 IPI (PMID 7681836) records CCK binding to its
receptor. Dufresne, Seva and Fourmy 2006 (Physiol Rev 86:805, review
of binding studies): CCK1R and CCK2R bind sulfated CCK with similar
high affinity, and CCK1R discriminates against gastrin and
nonsulfated CCK by some 500 to 1000 fold. So CCKAR is given the
CCKBR binding scheme for CCK and no gastrin binding. The packaged
cohort is the sulfated one.

Occupied surface CCKAR exchanges GTP onto Gq, as occupied CCKBR
does. Second step affected: CCK on CCKAR is absent from CCKBR, which
leaves more CCKBR to gastrin, and both receptors draw on the one
resting Gq pool that feeds phospholipase C. Internalized complexes do
not signal.

CCKAR starts absent, with no supply or loss over the pulse, as for
CCKBR. Compare gastrin-bound CCKBR and active Gq at equal released
CCK across CCKAR. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_cckbr import PeptideBinding, active, cck, gdp, gtp, resting, signal
from runs.contributions.l08_ildr1 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HormoneDispersal(Component):
    source = (
        "Assumed: 1/T first-order passage of a released load into "
        "the outside cohort, standing for diffusion from the release "
        "site. One load U is one peptide U (l05_tpst1). No extracellular "
        "degradation is modeled."
    )
    loads: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    dispersal = parameter(1 / T, nonnegative=True)
    disperse = flow(source=loads, target=outside, rate=dispersal * loads, publish_total=True)


class SulfatedPeptideBinding(PeptideBinding):
    source = (
        "P06307, Physiol Rev 86:805. No constant is transcribed. "
        "Borrowed: the CCKBR scheme of l01_cckbr for CCK, 1/(U T) "
        "association, 2 T residence, uptake matching release, internal "
        "complexes retained. Equal affinity at the two receptors for "
        "sulfated CCK follows the review."
    )


class GqExchange(Component):
    source = (
        "CCK1R couples to Gq and phospholipase C (Physiol Rev 86:805). "
        "Borrow the MRGPRX4 activation coefficient, as l01_cckbr does. "
        "One GTP replaces one GDP per exchange. The receptor complex "
        "is retained. Hydrolysis and PLC are the existing ones."
    )
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    exchange = cycle(
        rate=signal.activation * occupied * inactive * donor,
        per_cycle=[move(1, inactive, engaged), move(1, donor, displaced)], publish_extent=True,
    )


surface, bound, internal = states = tuple(
    cell.stock(cytosol, name, U) for name in ("surface_cckar", "cck_cckar", "internal_cck_cckar")
)
parts: tuple[Component, ...] = (
    HormoneDispersal(loads=released, outside=cck).named("l05b_cck_dispersal"),
    SulfatedPeptideBinding(receptor=surface, ligand=cck, occupied=bound,
                           internal=internal).named("l05b_cck_cckar_binding"),
    GqExchange(occupied=bound, inactive=resting, engaged=active, donor=gtp,
               displaced=gdp).named("l05b_cckar_gq_exchange"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
