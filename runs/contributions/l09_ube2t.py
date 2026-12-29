"""A reversible nuclear FANCD2 modification in preassembled ID2.

R03 Q9NPD8 row 701608 IDA. Human protein reconstitution
doi:10.1038/s41467-019-10408-5 supports UBE2T-dependent transfer
and DNA-dependent USP1–UAF1 removal. Count only permissive complexes,
pool DNA association and retain FANCI in both states. No repair outcome
is assigned. Released ubiquitin is uncharged and unavailable for reuse
until activation is modeled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_ube2d1 import Activation
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Id2Cycle(Component):
    source = (
        "Q9NPD8 GO:0004842. Assume equal 1 U/T transfer and removal "
        "at unit inputs, matching UBE2D1 scale. Active ligase counts "
        "FANCL-bearing units and editor counts competent USP1–UAF1."
    )
    site: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    editing = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * ligase * loaded * available,
                 per_cycle=[spend(1, loaded), spend(1, available), form(1, site), form(1, marked)],
                 publish_extent=True)
    erase = cycle(rate=editing * editor * marked,
                  per_cycle=[spend(1, marked), form(1, available), form(1, released)])


site = cell.stock(nucleus, "free_ube2t", U)
loaded = cell.stock(nucleus, "charged_ube2t", U)
ligase = cell.stock(nucleus, "competent_fancl_complex", U)
editor = cell.stock(nucleus, "active_usp1_uaf1", U)
available = cell.stock(nucleus, "available_fanci_fancd2", U)
marked = cell.stock(nucleus, "fanci_fancd2_ub", U)
released = cell.stock(nucleus, "released_ubiquitin", U)
activation = Activation(site=site, package=nuclear_donor, charged=loaded).named("allocate_ube2t")
editing = Id2Cycle(site=site, loaded=loaded, ligase=ligase, editor=editor,
                   available=available, marked=marked, released=released)
parts: tuple[Component, ...] = (
    activation, editing, Access(pool=site).named("ube2t_access"),
    *(synthesis(s, 0.025 * U / T, source="Assume replacement of 0.25 U idle machinery.")
      for s in (site, ligase, editor)),
    *(degradation(s, 0.1 / T, source="Assume 10 T lifetime, loaded E2 protected.")
      for s in (site, ligase, editor)),
)
# Loaded + marked + released counts donor allocation from the budget
# shared with H3 marking. ID2 is conserved across the two client states.
start: dict[Stock, Quantity] = {
    site: 0.25 * U, loaded: 0 * U, ligase: 0.25 * U, editor: 0.25 * U,
    available: 0.25 * U, marked: 0 * U, released: 0 * U,
}
