"""Exchange a finite leucine pulse for alanine and follow one translation demand.

The shared cytosol inventory uses suffixes to distinguish outside reservoirs.
Amounts are U, time is T. The optional surface-protein message starts absent
to preserve existing ribosome cohorts. Its translated products enter COPII.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l11_copii, translation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeutralExchange(Component):
    source = (
        "R03 CPX-8186 Description and roster P08195-1(1), Q9UHI5(1), "
        "ECO:0000353. Meier et al. PMID 11847106, Xenopus oocyte HPLC "
        "influx and efflux: borrow obligatory 1:1 exchange. Alanine and "
        "leucine selected from packet. Assume equal effective volumes, "
        "low occupancy and symmetric encounter coefficients for this pair. "
        "Observed asymmetric apparent affinities in concentration units "
        "cannot calibrate these amounts. Fixed assembled surface LAT2-4F2 "
        "absorbs trafficking and maintenance during a short pulse."
    )
    carrier: Stock = reads_amount(U)
    leu_in: Stock = reads_amount(U)
    leu_out: Stock = reads_amount(U)
    ala_in: Stock = reads_amount(U)
    ala_out: Stock = reads_amount(U)
    exchange = parameter(0.5 / (U * U * T), nonnegative=True)
    inward = cycle(
        rate=exchange * carrier * leu_out * ala_in,
        per_cycle=[spend(1, leu_out), spend(1, ala_in), form(1, leu_in), form(1, ala_out)],
        publish_extent=True,
    )
    outward = cycle(
        rate=exchange * carrier * leu_in * ala_out,
        per_cycle=[spend(1, leu_in), spend(1, ala_out), form(1, leu_out), form(1, ala_in)],
        publish_extent=True,
    )


class CargoTranslation(Component):
    source = (
        "CPX-5223 Description (inferred) and shared Translation initiation "
        "law. Assume one limiting leucine equivalent per surface protein "
        "equivalent, with charging, other residues, energy and ER entry "
        "implicit. This cohort alone tracks leucine. Completion waits for "
        "leucine and releases the same ribosome. Synthetic rates allow "
        "exchange and completion within several T at unit amounts."
    )
    free: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(leucine, capacity=ceiling * leucine, grant=proportional)
    initiate = flow(source=free, target=engaged, rate=loading * message * free, publish_total=True)
    complete = cycle(
        rate=completion * leucine * engaged,
        per_cycle=[spend(1, leucine), spend(1, engaged), form(1, free), form(1, product)],
        publish_extent=True,
    )


carrier = cell.stock(cytosol, "surface_lat2_4f2", U)
leucine = cell.stock(cytosol, "leucine", U)
alanine = cell.stock(cytosol, "alanine", U)
outside_leu = cell.stock(cytosol, "leucine_outside", U)
outside_ala = cell.stock(cytosol, "alanine_outside", U)
message = cell.stock(cytosol, "surface_protein_mrna", U)
engaged = cell.stock(cytosol, "surface_protein_ribosomes", U)
transport = NeutralExchange(
    carrier=carrier, leu_in=leucine, leu_out=outside_leu, ala_in=alanine, ala_out=outside_ala,
)
synthesis = CargoTranslation(
    free=translation.free, message=message, engaged=engaged, leucine=leucine, product=l11_copii.er,
)
parts: tuple[Component, ...] = (transport, synthesis)
# Synthetic separated substrates. Empty compartments refer only to this pulse.
start: dict[Stock, Quantity] = {
    carrier: 1 * U, leucine: 0 * U, alanine: 1 * U, outside_leu: 1 * U,
    outside_ala: 0 * U, message: 0 * U, engaged: 0 * U,
}
