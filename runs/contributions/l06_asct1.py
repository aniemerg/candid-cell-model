"""L-serine and L-alanine exchange during a short inward sodium drive.

Supply 0.3 U external serine with a fixed free tRNA-Ala cohort and compare
ASCT1 transport on or off. Follow AARS1 charging and LAT2 leucine entry.
One serine changes sides for every alanine transferred. Both bath and
cytosol follow the adjacent-reservoir convention of l10_nak.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l10_nak as pump, l11_lat2 as lat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineExchange(Component):
    source = (
        "P43007 rows 269437 and 269449 (IDA), UniProt P43007 exchange "
        "reactions. Assume one inward Na per exchange in either substrate "
        "orientation. Ignore leak, voltage and reversal of sodium drive. "
        "PMC8773628 Fig 3, expressed ASCT1 inward-facing current fit "
        "77 ± 34 micromolar L-serine. Borrow this apparent midpoint for "
        "both sides with 1 U serine per mM as in the SNAT1 pulse. "
        "Assume low alanine occupancy and 0.3/T alanine removal at "
        "saturating serine, 3 U external Na and 1 U carrier. Share bath alanine "
        "above 2/T, using l10_nak for sodium allocation."
    )
    active: Stock = reads_amount(U)
    ser_in: Stock = reads_amount(U)
    ser_out: Stock = reads_amount(U)
    ala_in: Stock = reads_amount(U)
    ala_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    alanine_access = share(ala_out, capacity=ceiling * ala_out, grant=proportional)
    transport = parameter(0.1 / (U * U * T), nonnegative=True)
    uptake = cycle(
        rate=transport * active * na_out * ala_in * ser_out / (ser_out + 0.077 * U),
        per_cycle=[spend(1, na_out), spend(1, ala_in), spend(1, ser_out),
                   form(1, na_in), form(1, ala_out), form(1, ser_in)],
        publish_extent=True,
    )
    efflux = cycle(
        rate=transport * active * na_out * ala_out * ser_in / (ser_in + 0.077 * U),
        per_cycle=[spend(1, na_out), spend(1, ala_out), spend(1, ser_in),
                   form(1, na_in), form(1, ala_in), form(1, ser_out)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_asct1", U)
serine = cell.stock(cytosol, "serine", U)
outside = cell.stock(cytosol, "serine_outside", U)
exchange = SerineExchange(
    active=active, ser_in=serine, ser_out=outside, ala_in=lat.alanine, ala_out=lat.outside_ala,
    na_in=pump.sodium_in, na_out=pump.sodium_out,
)
supply = synthesis(active, 0.05 * U / T, source="Assume effective delivery balances basal loss.")
loss = degradation(active, 0.05 / T, source="Synthetic 20 T surface lifetime, slow versus exchange.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Empty serine pulse in the reference run, synthetic transporter abundance.
start: dict[Stock, Quantity] = {active: 1 * U, serine: 0 * U, outside: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l06_asct1_active_access"),
)
