"""Q9H9A5. Human reconstitution doi:10.1038/s41467-019-11094-z
supports a NOT10:NOT11 heterodimer joining NOT1 and contributing
RNA contacts. Model its incremental role when CAF40 stimulation
is limited. Keep the same CCR4a substrates without attributing
target specificity to CNOT10. One heterodimer per CNOT1 scaffold,
retained with CNOT7 and CNOT6 through each shortening.

Assume association 2/(U T) and dissociation 0.5/T for each
interaction as in CCR4a capture. Use a modest assumed 25% increase
over basal activity at equal complex abundance. Vary CNOT10 with
matched CNOT11 and follow VAPA guide return and CNOT6L turnover.
Count each joined enzyme in both module totals and 68 AMP per RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_cnot6 as ccr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


ten, eleven, dimer, joined = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_cnot10", "available_cnot11", "cnot10_cnot11", "ccr4a_cnot10_cnot11",
    )
)
parts: tuple[Component, ...] = (
    CapPartner(cap=ten, partner=eleven, occupied=dimer).named("cnot10_cnot11_pair"),
    Access(pool=dimer).named("not10_not11_access"),
    Access(pool=ccr.complete).named("ccr4a_module_access"),
    CapPartner(cap=ccr.complete, partner=dimer, occupied=joined).named("ccr4a_not10_not11"),
    *(ccr.Ccr4aShortening(enzyme=joined, occupied=bound, inactive=inactive,
                          ready=ccr.other.vapa.ready, amp=ccr.other.module.caf.amp,
                          activity=1.25 / (U * T)).named("not10_shorten_" + name)
      for name, bound, inactive in (
          ("vapa", ccr.other.vapa.bound, ccr.other.inactive),
          ("cnot6l", ccr.other.module.target.held, ccr.other.module.target.inactive),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
