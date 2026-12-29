"""An inducible nuclear eNoSC cohort competes for SIRT1 and silences rDNA.

R03 CPX-467 ComplexTab 143 Description, ECO:0000353. PMID 23897426
(H1299 cell binding and pre-rRNA assays) supports competition between RNA
and SIRT1 for NML. Use productive Pol I as a nascent RNA proxy rather than
the accumulated released RNA. The inhibitory factor is illustrative, not
a measured binding constant. No glucose concentrations or time calibration.

Assume one SIRT1 per NML/SUV39H1 scaffold unit, as packet multiplicities
are unknown. Conserve pre-existing proteins over this short interval and
return released SIRT1 to the H4 pool. Induction represents the additional
association during scarcity, off in the reference run. All U and T scales
are assumed. Silent slots retain their SL1 capacity for later reuse.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l07_sl1 as r
from runs.contributions.l07_sirt1 import sirt1
from runs.nuclear_inventory import cell, nucleus


class EnoscAssembly(Component):
    source = "CPX-467 and PMID 23897426. Assume rapid equilibrium for RNA competition."
    scaffold: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    induction = parameter(0 / (U * T), nonnegative=True)
    competition = parameter(4 / U, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=induction * scaffold * available / (1 + competition * nascent),
        per_cycle=[spend(1, scaffold), spend(1, available), form(1, active)],
    )
    unbind = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, scaffold), form(1, available)],
    )


class RdnaSilencing(Component):
    source = (
        "CPX-467 GO:0000183. Lump local H3 deacetylation and methylation "
        "into loss of access, with local cofactors buffered separately from "
        "H4-specific NAD+. Only unoccupied promoters can become silent."
    )
    enzyme: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(ready, capacity=ceiling * ready, grant=proportional)
    silence = flow(source=ready, target=silent, rate=activity * enzyme * ready)
    reopen = flow(source=silent, target=ready, rate=recovery * silent)


scaffold = cell.stock(nucleus, "nml_suv39h1_scaffold", U)
enosc = cell.stock(nucleus, "induced_enosc", U)
silent = cell.stock(nucleus, "silent_rdna_promoters", U)
start: dict[Stock, Quantity] = {scaffold: 1 * U, enosc: 0 * U, silent: 0 * U}
assembly = EnoscAssembly(
    scaffold=scaffold, available=sirt1, active=enosc, nascent=r.productive,
)
silencing = RdnaSilencing(enzyme=enosc, ready=r.sl1_ready, silent=silent)
parts: tuple[Component, ...] = (assembly, silencing)
