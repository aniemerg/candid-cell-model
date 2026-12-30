"""Substrate competition during oxidative folding in the ER.

PMC3091233 supports exchange of a disulfide between oxidized PDI and a
client in the human ERO1A pathway. Use the existing shared PDIA1 site
equivalents. The cell has separate reactions for their reoxidation.
PDIA1 identity for any given client, the number of exchanges represented
and all kinetic choices are modeling assumptions. One site represents
one disulfide equivalent. No count of native conformers is implied.

The zero-bond cohorts for glycoproteins have already passed through the
signal and OST stages. Process these without assuming that a skipped
glycan affects PDI kinetics or that all glycans precede all disulfides.
New, unconnected substrates come from the same finite ribosomes and
signal peptidase. As in processing_clients, their nCPM scale is taken
from the Human Protein Atlas Single Cell Type Resource (CC BY 4.0).
"""

from dataclasses import dataclass

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ero1b import oxidized, reduced
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active as spc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.processing_clients import Client, HoldClient, translated_product
from runs.protein_turnover import degradation


class Exchange(Component):
    source = "Assume rapid exchange on collision with an exposed pair of thiols."
    incoming: Stock = reads_amount(U)
    outgoing: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    exchange = cycle(
        rate=association * incoming * donor,
        per_cycle=[move(1, incoming, outgoing), move(1, donor, acceptor)],
        publish_extent=True,
    )


class Resolution(Component):
    source = "Assume one oxidized PDI site and one client are held until escape or resolution."
    occupied: Stock = reads_amount(U)
    outgoing: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    resolution = parameter(1 / T, nonnegative=True)
    exchange = cycle(
        rate=resolution * occupied,
        per_cycle=[spend(1, occupied), form(1, outgoing), form(1, acceptor)],
        publish_extent=True,
    )


@dataclass(frozen=True)
class Folding:
    parts: tuple[Component, ...]
    start: dict[Stock, Quantity]
    endpoints: tuple[Stock, ...]


def oxidation(gene: str, capture: tuple[Quantity, ...], escape: Quantity,
              resolution: Quantity, *, prior: Client | None = None,
              baseline: Quantity | None = None, completion: Quantity | None = None) -> Folding:
    """Track each chain separately through its selected exchanges and exit."""
    base = "er_" + gene.lower() + "_oxidation_"
    parts: list[Component] = []
    start = {}
    exit_source = "Assume a 20 T mean residence for each free processing state."
    if prior is None:
        if baseline is None or completion is None:
            raise ValueError("A new folding client needs a message amount and completion rate")
        new = cell.stock(cytosol, base + "new", U)
        available = cell.stock(cytosol, base + "available", U)
        signal = cell.stock(cytosol, base + "signal", U)
        entry, decay, trn, messages = translated_product(
            gene.lower() + "_er_", baseline, True, completion, new,
        )
        start.update(messages)
        start.update({new: 0 * U, available: 0 * U, signal: 0 * U})
        parts.extend((
            entry, decay, trn,
            CadherinSignalRemoval(chain=new, enzyme=spc, product=available,
                                  signal=signal).named(base + "cleavage"),
            degradation(signal, 1 / T, source="Assume rapid signal disposal."),
            degradation(available, 0.05 / T, source=exit_source),
        ))
        cohorts = (("client_", available),)
    else:
        # Both original exits remain in the upstream owner. Extend each
        # trajectory once, retaining the presence or absence of its glycan.
        cohorts = (("skipped_", prior.plain), ("glc2_", prior.processed))

    endpoints = []
    for cohort, substrate in cohorts:
        for number, rate in enumerate(capture, 1):
            prefix = base + cohort + str(number) + "_"
            product = cell.stock(cytosol, prefix + "product", U)
            start[product] = 0 * U
            parts.append(Access(pool=substrate).named(prefix + "input_access"))
            if resolution.value:
                held = cell.stock(cytosol, prefix + "occupied", U)
                start[held] = 0 * U
                parts.extend((
                    HoldClient(enzyme=oxidized, client=substrate, occupied=held,
                               association=rate, dissociation=escape).named(prefix + "hold"),
                    Access(pool=held).named(prefix + "bound_access"),
                    Resolution(occupied=held, outgoing=product, acceptor=reduced,
                               resolution=resolution).named(prefix + "resolve"),
                ))
            else:
                parts.append(Exchange(
                    incoming=substrate, outgoing=product, donor=oxidized,
                    acceptor=reduced, association=rate,
                ).named(prefix + "exchange"))
            parts.append(degradation(product, 0.05 / T, source=exit_source))
            substrate = product
        endpoints.append(substrate)
    return Folding(tuple(parts), start, tuple(endpoints))
