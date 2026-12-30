"""Use CMP released during dystroglycan processing to import CMP-Neu5Ac.

Supply 1 U each of cytosolic donor and pre-sialylated core 1 with the
dystroglycan acceptor pulse. Vary ST6GALNAC2 activity and follow residual
luminal donor available for galactose sialylation. Each modification
regenerates one exchangeable CMP. The first sialic acid already belongs
to the acceptor. Use the existing Golgi stock convention.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_dystroglycan import cmp, golgi_stock
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiSialylation(Component):
    source = (
        "Q9UJ37 rows 747061 and 747062 (IDA). UniProt Q9UJ37 catalytic "
        "activity specifies the GalNAc of alpha2,3-sialylated core 1 as "
        "an acceptor. Reactome R-HSA-727807 human SLC35A1 exchanges "
        "one cytosolic donor for one luminal CMP. Model net uptake "
        "during a pulse and unsaturated transfer with buffered protons. "
        "Borrow 1/T fractional rates at unit partners from the model "
        "dystroglycan route."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor_c: Stock = reads_amount(U)
    donor_g: Stock = reads_amount(U)
    cmp_g: Stock = reads_amount(U)
    cmp_c: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(
        rate=transport * carrier * donor_c * cmp_g,
        per_cycle=[spend(1, donor_c), spend(1, cmp_g), form(1, donor_g), form(1, cmp_c)],
        publish_extent=True,
    )
    modify = cycle(
        rate=activity * enzyme * mono * donor_g,
        per_cycle=[spend(1, mono), spend(1, donor_g), form(1, di), form(1, cmp_g)],
        publish_extent=True,
    )


carrier = golgi_stock("active_slc35a1")
enzyme = golgi_stock("active_st6galnac2")
donor = golgi_stock("cmp_neu5ac")
cytosolic_donor = cell.stock(cytosol, "cmp_neu5ac", U)
cytosolic_cmp = cell.stock(cytosol, "cmp", U)
mono = golgi_stock("sialyl_t")
di = golgi_stock("disialyl_t")
route = GolgiSialylation(
    carrier=carrier, enzyme=enzyme, donor_c=cytosolic_donor, donor_g=donor,
    cmp_g=cmp, cmp_c=cytosolic_cmp, mono=mono, di=di,
)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(e, 0.05 * U / T, source="Assume balanced Golgi delivery at 1 U.")
      for e in (carrier, enzyme)),
    *(degradation(e, 0.05 / T, source="Borrow effective dystroglycan machinery turnover.")
      for e in (carrier, enzyme)),
)
start: dict[Stock, Quantity] = {
    carrier: 1 * U, enzyme: 1 * U, donor: 0 * U, cytosolic_donor: 0 * U,
    cytosolic_cmp: 0 * U, mono: 0 * U, di: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l06_st6galnac2_carrier_access"),
)
