"""O60662. The CRL3 that tags NRAP also tags its own KLHL41 adaptor.

PMID 15983046 (Zhang et al. 2005, human cell lines; abstract read) is the
study UniProt cites for KLHL41 in a CUL3-RBX1 complex. It shows that
KEAP1 and three further BTB-Kelch proteins, among them Sarcosin, the old
name of KLHL41, are ubiquitinated by a CUL3-dependent complex. For KEAP1,
which it follows in detail, that ubiquitination rises under
quinone-induced oxidative stress, runs in parallel with the loss of
KEAP1-dependent ubiquitination of NRF2, lowers steady-state KEAP1, and
does so most in cells that cannot make glutathione. Proteasome inhibitors
do not prevent the loss, so the route is proteasome-independent. The
authors read this as a switch from substrate to adaptor ubiquitination.
UniProt records the same for KLHL41: ubiquitinated by CUL3 and RBX1 and
probably degraded independently of the proteasome, with quinone stress
raising it.

l09_klhl41 assembles CRL3-KLHL41 on the shared paired CUL3-RBX1 core of
l09_spop, tags NRAP and sends it to the proteasome, and gives the
assembled ligase only a flat whole-complex loss. The switch was missing:
nothing moved the ligase from tagging its client to tagging itself.

Here the assembled ligase spends one charged ubiquitin package from the
same cytosolic pool of l09_fem1a that NRAP tagging uses, and marks its own
adaptor. The marked complex then comes apart without the proteasome: the
paired CUL3 core goes back to l09_spop, where SPOP, KLHL5, KLHL15 and the
other adaptors can take it, and the adaptor leaves as cleared material.
So a KLHL41 pulse under stress both stops tagging NRAP and hands CUL3 to
other adaptors, and NRAP survives longer for thin-filament assembly.

The stress dependence is carried by cytosolic reduced glutathione from
l06_cth, which the conjugating and peroxidase routes of this cell share:
the rate falls as glutathione rises. That is the paper's glutathione
result turned into a rate law, not a measurement, and the quinone itself
is not in the cell. Cytosolic glutathione starts at zero in l06_cth and is
made only when cysteine and glutamate are supplied, so by default this
route runs at its maximum rate per unit ligase, which matches the paper's
glutathione-free cells rather than a normal one; that is the starting
state of the glutathione pathway, not a claim about either. The adaptor
itself starts at zero in l09_klhl41, so nothing happens without a muscle
pulse and the default cell is unchanged.

Compare NRAP tagging, free CUL3 cores and SPOP or KLHL5 output across an
adaptor pulse with glutathione high and low. Count a marked complex as one
adaptor, one core and one package. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_klhl41 import active
from runs.contributions.l09_spop import core_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptorSwitch(Component):
    source = (
        "PMID 15983046 for adaptor ubiquitination by the CUL3 complex, for "
        "the glutathione dependence and for the proteasome-independent "
        "loss; no rate, site or chain length is reported for any of it. "
        "Borrow the 1/(U T) per-package transfer that l09_spop Tagging uses "
        "for clients, so at unit ligase and donor the adaptor is marked at "
        "the same scale as a client, which the switch the paper describes "
        "makes plausible but which was not measured. One package stands for "
        "the whole chain. Assume a 1 U half response on reduced glutathione, "
        "which is the scale of the other cytosolic thiol responses here, and "
        "complete inhibition only at "
        "saturating glutathione. Assume the marked complex comes apart at "
        "0.5/T, five times the flat whole-complex loss l09_klhl41 keeps for "
        "other routes, returning the core intact; whether the core is "
        "really released is not resolved. Cis and trans are not resolved."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    breakdown = parameter(0.5 / T, nonnegative=True)
    self_tag = cycle(rate=transfer * ligase * donor * half / (half + thiol),
                     per_cycle=[move(1, ligase, marked), spend(1, donor)], publish_extent=True)
    disassemble = cycle(rate=breakdown * marked,
                        per_cycle=[spend(1, marked), form(1, core), form(1, cleared)],
                        publish_extent=True)


marked, cleared = states = tuple(cell.stock(cytosol, key, U) for key in (
    "crl3_klhl41_adaptor_ub", "klhl41_cleared_equivalents",
))
# The ligase, the packages, the CUL3 core and glutathione all keep the
# declarations, starting amounts, supplies and policies of their own files.
parts: tuple[Component, ...] = (
    AdaptorSwitch(ligase=active, donor=donor, thiol=gsh, marked=marked, core=core_c,
                  cleared=cleared).named("l09_klhl41_adaptor_switch"),
    Access(pool=marked).named("l09_crl3_klhl41_ub_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
