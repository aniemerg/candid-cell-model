"""R-HSA-6806775 and PMID 9404889. Human U4/U6 proteins
copurify in a tight complex. Assume one PPIH per matched PRPF3
and PRPF4 pair. Model the structural role only. Treat capture
by nascent U4 with SART3-loaded U6 as stable incorporation.
Assume PPIH remains allocated to this recycling cohort regardless
of transient displacement, like the PRPF3:PRPF4 allotment.
Only the ordinary U5 joining step returns SART3.

At matched U4 cores and PRPF3:PRPF4 compare free PPIH pulses
for SART3:U6 use and U5 demand. Include the trimer and its
cumulative incorporation in PPIH totals. Each commitment takes
one U4 and one U6, without passing the same U4 through the
existing single-particle completion route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_u4_snu13 as precursor, l04_u46 as pair
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PrpModuleCapture(Component):
    source = "Borrow 0.5 T SART3 annealing at unit inputs, rapid trimer docking implicit."
    module: Stock = reads_amount(U)
    u4: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(2 / (U * U * T), nonnegative=True)
    pair_rna = cycle(rate=binding * module * u4 * carried,
                     per_cycle=[move(1, carried, product), spend(1, module), spend(1, u4)],
                     publish_extent=True)


free = cell.stock(nucleus, "available_ppih", U)
trimer = cell.stock(nucleus, "ppih_prpf4_prpf3", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional nuclear PPIH pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime beyond assembly."),
    *(Access(pool=s).named("ppih_" + name) for name, s in (
        ("free_access", free), ("module_access", trimer), ("partners_access", precursor.partners),
        ("u4_access", precursor.loaded), ("u6_access", pair.carried),
    )),
    # Assume unit capture and 4 T trimer residence as for stable nuclear partners.
    CapPartner(cap=precursor.partners, partner=free, occupied=trimer,
               association=1 / (U * T), dissociation=0.25 / T).named("ppih_assembly"),
    PrpModuleCapture(module=trimer, u4=precursor.loaded, carried=pair.carried, product=pair.pair),
)
start: dict[Stock, Quantity] = {free: 0 * U, trimer: 0 * U}
