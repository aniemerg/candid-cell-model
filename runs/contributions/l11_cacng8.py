"""Compare local sodium uptake and DNM3 recycling as PSD95 is
partitioned between AMPA and NMDA receptors. Count one receptor
and two gamma8 per decorated or retained unit, one DLG4 per retained.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_dlg4 import dlg4
from runs.contributions.l08_gria2 import LocalGlua2, local, outside, sodium_out, sodium_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Decorate(Component):
    source = (
        "Q8WXS5 PMC6513756 HEK293 cryo-EM GluA1/2 with two gamma8. "
        "Condition local edited receptors on that composition. Lump "
        "two contacts at 1/(U² T) and 0.5/T release. Keep existing "
        "time-averaged sodium drive because measured deactivation times "
        "do not set steady current. Require dissociation before uptake."
    )
    receptor: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=association * receptor * auxiliary * auxiliary,
                   per_cycle=[move(1, receptor, occupied), spend(2, auxiliary)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, receptor), form(2, auxiliary)])


class Anchor(SkaPairing):
    source = (
        "PMC3206644 mouse hippocampal gamma8 PDZ-dependent PSD95 "
        "association. Assume one scaffold position suffices. Borrow "
        "SALM2 1/(U T) capture and 4 T residence. Stable pulse."
    )


free, decorated, retained = (cell.stock(cytosol, name, U) for name in (
    "surface_cacng8", "local_glua12_two_cacng8", "dlg4_glua12_two_cacng8"))
parts: tuple[Component, ...] = (
    Decorate(receptor=local, auxiliary=free, occupied=decorated),
    Anchor(first=decorated, second=dlg4, pair=retained, off=0.25 / T),
    Access(pool=decorated).named("cacng8_ampa_access"),
    *(LocalGlua2(receptors=s, ligand=outside, bath=sodium_out, cyt=sodium_in).named(name)
      for s, name in ((decorated, "tarp8_entry"), (retained, "dlg4_tarp8_entry"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, decorated, retained)}
