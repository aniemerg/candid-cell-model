"""R-HSA-5665659, PMID 10958683. RAC1-dependent FMNL1 cargo capture.

Choose PFN2 from the FH1 alternatives and isolate elongation on existing
ends. Assume GTP-RAC1 is retained until end release and one available
RAC1 activates one functional dimer. Compare Armus activity and FMNL2
cargo delivery across FMNL1 pulses at fixed RAC1 and profilactin.

Count recruited, growing and loaded toward RAC1 and FMNL1 totals.
Growing and loaded each contain a terminal ACTB and an end, loaded
also holds one PFN2:ACTB. Addition returns free profilin and one
polymer equivalent with nucleotide buffered. No new end creation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l12_fmnl2_end as ends
from runs.contributions.l01_fmnl2_pfn2 import ProfilinDelivery, ProfilinDock
from runs.contributions.l01_pfn2 import bound, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RacFormin(ends.BarbedGrowth):
    source = (
        "Transfer FMNL2 unit recruitment and capture, 2 T RAC1 and "
        "4 T end residence. Disable implicit profilin supply here. "
        "Borrow explicit FMNL2 cargo docking and incorporation rates."
    )


dimer, recruited, growing, loaded = states = tuple(cell.stock(cytosol, label, U) for label in (
    "membrane_ready_fmnl1", "rac1_fmnl1", "rac1_fmnl1_terminal_actb", "rac1_fmnl1_end_pfn2_actb",
))
parts: tuple[Component, ...] = (
    RacFormin(free=dimer, switch=rac, recruited=recruited, end=ends.vacant,
              polymer=ends.filament, growing=growing, monomer=ends.actb_protein,
              extend=0 / (U * T)),
    ProfilinDock(receptor=growing, sites=bound, occupied=loaded).named("fmnl1_pfn2_dock"),
    ProfilinDelivery(loaded=loaded, end=growing, polymer=ends.filament,
                     profilin=free).named("fmnl1_pfn2_delivery"),
    Access(pool=dimer).named("fmnl1_dimer_access"),
    Access(pool=recruited).named("fmnl1_rac1_access"),
    Access(pool=growing).named("fmnl1_end_access"),
    Access(pool=loaded).named("fmnl1_cargo_access"),
    synthesis(dimer, 0 * U / T, source="Optional assembled FMNL1 pulse."),
    degradation(dimer, 0.05 / T, source="Assume free lifetime 20 T as for FMNL3."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
