"""R-HSA-9932836. One BAF45 position per canonical ARID scaffold.

PMIDs 30343899 and 17640523. Resolve DPF2 and optional neuronal DPF1.
DPF3 remains in the muscle cohort. Assume either ARID background can
accommodate either input. SS18L1-DPF1 in l07_crest represents matched
partners for future neuronal exchange, without asserting direct binding.
At fixed DPF2, DPF1 can leave more DPF2 available to esBAF. Count DPF1
across free, reserved, both cores and exchanged neuronal partners.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_cbaf_arid import core_a, core_b
from runs.contributions.l07_crest import crest
from runs.contributions.l07_esbaf45 import BAF45Binding, dpf2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class DpfCapture(BAF45Binding):
    source = "Assume esBAF 1/(U T) capture and 2 T residence for both alternatives."


class CrestAllotment(BAF45Binding):
    source = "Assume redistribution on the DPF capture timescale. Closed structural pulse."


dpf1 = cell.stock(nucleus, "free_dpf1", U)
ss18l1 = cell.stock(nucleus, "available_ss18l1", U)
start: dict[Stock, Quantity] = {dpf1: 0 * U, ss18l1: 0 * U}
parts: tuple[Component, ...] = (
    CrestAllotment(scaffold=ss18l1, partner=dpf1, assembled=crest),
    *(RemodelerAccess(pool=s).named("cbaf_access_" + s.key.replace(".", "_"))
      for s in (core_a, core_b, dpf1, dpf2, crest)),
)
decorated = {}
for variant, core in (("a", core_a), ("b", core_b)):
    for number, reader in ((1, dpf1), (2, dpf2)):
        name = f"cbaf_arid1{variant}_dpf{number}"
        loaded = cell.stock(nucleus, name, U)
        decorated[variant, number] = loaded
        start[loaded] = 0 * U
        parts += (DpfCapture(scaffold=core, partner=reader, assembled=loaded).named(name + "_load"),)
