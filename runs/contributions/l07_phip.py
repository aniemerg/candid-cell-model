"""PHIP occupancy makes a finite fraction of nuclear CRL4 unavailable.

Q8WWQ0 GO:0140566 IDA 577170 and PMC5710144 (human BRWD2 reader
binding, COMPASS-dependent chromatin recruitment) motivate H3K4me1 as
one recruitment signal. Additional methyl and acetyl states are unresolved.
PMID 34171797 supports RepID association with CRL4. Assume reader docking
precedes reversible CUL4A–DDB1 capture. This order and the choice of
CUL4A are illustrative. No substrate ubiquitylation is assigned.

Supply 0.5 U PHIP to compare against the default no-pulse cohort.
The reader follows transient KMT2A product without spending a tail.
Docked PHIP cannot leave until its CRL4 set returns. Include both docked
forms in reader and slot balances and the assembled form in DDB1 and
CUL4A balances. Existing CRBN and DCAF5 routes compete for those pools.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.acetylation import ReaderRecruitment
from runs.contributions import l09_crbn as crl
from runs.contributions.l07_kmt2a import me1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class PHIPBinding(ReaderRecruitment):
    source = "PMC5710144. Use standard 2 T reader residence on separate synthetic slots."


class ReversibleCapture(Component):
    source = "PMID 34171797. Borrow CRBN encounter scale and assume a 2 T holding time."
    scaffold: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(
        rate=binding * scaffold * adaptor * receptor,
        per_cycle=[spend(1, scaffold), spend(1, adaptor), spend(1, receptor), form(1, active)],
    )
    release = parameter(0.5 / T, nonnegative=True)
    detach = cycle(
        rate=release * active,
        per_cycle=[
            spend(1, active), form(1, scaffold),
            form(1, adaptor), form(1, receptor),
        ],
    )


phip = cell.stock(nucleus, "free_phip", U)
slots = cell.stock(nucleus, "phip_slots", U)
docked = cell.stock(nucleus, "docked_phip", U)
assembled = cell.stock(nucleus, "phip_crl4a", U)
start: dict[Stock, Quantity] = {phip: 0 * U, slots: 1 * U, docked: 0 * U, assembled: 0 * U}
reader = PHIPBinding(signal=me1, free=phip, docks=slots, recruited=docked)
capture = ReversibleCapture(scaffold=crl.cul4a, adaptor=crl.ddb1, receptor=docked, active=assembled)
parts: tuple[Component, ...] = (
    reader, RemodelerAccess(pool=docked).named("phip_docked_access"), capture,
)
