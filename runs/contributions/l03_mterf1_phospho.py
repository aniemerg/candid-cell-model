"""UPM-Q99551. MTERF1 phosphorylation switches termination, not binding.

UniProt Q99551 PTM and PMID 15087485 (Prieto-Martin 2004, abstract
read, full text not read). The mature protein carries four phosphate
groups (rat). DNA binding is unaffected by phosphorylation state.
Only the phosphorylated form terminates, and dephosphorylation
inhibits termination by natural human MTERF1.

l03_mterf1 imports the unmarked chain and lets both forms compete for
the one accessible site. Here matrix ATP converts free unmarked chain
to the terminating form, and an effective phosphatase returns it.

Another component sees this through read-through. When matrix ATP is
short, more of the site is held by silent factor, so more POLRMT and
TEFM in l03_lsp pass into antisense rRNA travel and return later to
initiation. Silent factor also keeps terminating factor off the site.

Chains imported equal the four forms (free or bound, marked or not)
plus TEFM-arrested sites and degraded chains. Default MTERF1 message
is empty, so the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_mterf1 import active, unmarked
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate


class TerminationSwitch(Component):
    source = (
        "PMID 15087485 for direction and for four phosphates per chain "
        "(rat, borrowed). The abstract names no kinase or phosphatase, "
        "so both are absorbed in effective hazards. Assumed: 1/T at "
        "saturating ATP with the 1 U ATP midpoint used in l03_tfam, "
        "and 0.1/T removal, so about 90% of free chain is marked at "
        "high ATP. All four phosphates move in one step. DNA-bound "
        "factor changes state only after it leaves the site. Replace "
        "with enzyme stocks when they are identified."
    )
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    phosphorylation = parameter(1 / T, nonnegative=True)
    removal = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=phosphorylation * unmarked * atp / (1 * U + atp),
                 per_cycle=[move(1, unmarked, marked), move(4, atp, adp)], publish_extent=True)
    clear = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, unmarked), form(4, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    TerminationSwitch(unmarked=unmarked, marked=active, atp=atp_m, adp=adp_m,
                      pi=phosphate).named("l03b_mterf1_phosphorylation"),
)
# Illustrative: supply MTERF1 message and compare antisense rRNA
# polymerase at high and low matrix ATP. All stocks keep their starts
# with their owners.
start: dict[Stock, Quantity] = {}
