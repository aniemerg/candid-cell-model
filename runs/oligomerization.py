"""Finite assembly from two identical building blocks, in amounts of particles."""

from dataclasses import dataclass

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Pair(Component):
    """The pair contains two units of the input, which can itself be a dimer."""

    source = (
        "Illustrative dilute association with a symmetry factor for identical "
        "units and first-order dissociation. Neither constant is measured."
    )
    unit: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    combine = cycle(
        rate=0.5 * association * unit * unit,
        per_cycle=[spend(2, unit), form(1, pair)],
        publish_extent=True,
    )
    separate = cycle(
        rate=dissociation * pair,
        per_cycle=[spend(1, pair), form(2, unit)],
        publish_extent=True,
    )


@dataclass(frozen=True)
class Assembly:
    chain: Stock
    parts: tuple[Component, ...]
    start: dict[Stock, Quantity]


def _join(left: Stock, right: Stock, product: Stock, scale: int,
          on: Quantity, off: Quantity, crowding: Quantity, evidence: str) -> Component:
    """Only the terminal state may be measured in active chain equivalents."""
    if left is right and scale == 1 and not crowding.value:
        return Pair(unit=left, pair=product, association=on, dissociation=off)

    if left is right:
        class Matching(Component):
            source = evidence
            unit: Stock = reads_amount(U)
            pair: Stock = reads_amount(U)
            association = parameter(on, nonnegative=True)
            dissociation = parameter(off, nonnegative=True)
            occupancy = parameter(crowding, nonnegative=True)
            combine = cycle(
                rate=0.5 * association * unit * unit / (1 + 2 * occupancy * unit),
                per_cycle=[spend(2, unit), form(scale, pair)], publish_extent=True,
            )
            separate = cycle(
                rate=dissociation * pair / scale,
                per_cycle=[spend(scale, pair), form(2, unit)], publish_extent=True,
            )

        return Matching(unit=left, pair=product)

    class Extension(Component):
        source = evidence
        small: Stock = reads_amount(U)
        large: Stock = reads_amount(U)
        combined: Stock = reads_amount(U)
        association = parameter(on, nonnegative=True)
        dissociation = parameter(off, nonnegative=True)
        occupancy = parameter(crowding, nonnegative=True)
        extend = cycle(
            rate=association * small * large / (1 + occupancy * (small + large)),
            per_cycle=[spend(1, small), spend(1, large), form(scale, combined)],
            publish_extent=True,
        )
        separate = cycle(
            rate=dissociation * combined / scale,
            per_cycle=[spend(scale, combined), form(1, small), form(1, large)],
            publish_extent=True,
        )

    return Extension(small=left, large=right, combined=product)


def homomer(gene: str, location, active: Stock, steps: tuple[tuple[int, int, int], ...],
            *, particles: bool, association: Quantity, dissociation: Quantity,
            occupancy: Quantity, loss: Quantity, source: str) -> Assembly:
    """Route one gene's existing protein source through explicit assembly.

    Precursors are particles. The established active amount can count intact
    oligomers, or competent chains within them. For the latter, one completed
    N-mer gives N active equivalents and its dissociation spends N. The
    first-order active loss stays with the original owner in both cases.
    Occupancy is the reciprocal of a crowding scale in U, zero in the dilute
    limit. Precursor loss and assembly compete for each intermediate.
    """
    copies = steps[-1][2]
    prefix = gene.lower() + "_assembly_"
    chain = cell.stock(location, prefix + "chain", U)
    species = {1: chain}
    start = {chain: 0 * U}
    parts = []
    for left, right, size in steps:
        if left + right != size or size in species:
            raise ValueError(f"Invalid assembly step for {gene}")
        if size == copies:
            product = active
        else:
            product = cell.stock(location, prefix + str(size) + "mer", U)
            start[product] = 0 * U
        species[size] = product
        scale = copies if size == copies and not particles else 1
        join = _join(species[left], species[right], product, scale,
                     association, dissociation, occupancy, source)
        parts.append(join.named(prefix + "make_" + str(size)))
    for size, stock in species.items():
        parts.append(Access(pool=stock).named(prefix + "access_" + str(size)))
        if stock is not active:
            parts.append(degradation(stock, loss, source=source))
    return Assembly(chain=chain, parts=tuple(parts), start=start)
