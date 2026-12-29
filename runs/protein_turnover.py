"""Separately reusable sources and losses for an existing protein stock.

Use translation.Translation when a cytosolic template and ribosomes are
modeled. Its completion already supplies the protein. Add only the missing
process here. A catalytic reaction reads this same stock without consuming
it. See runs.methylation for one example.
"""

from collections.abc import Iterable

from cellmodel import Component, Flow, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from cellmodel.expr import Parameter


class Synthesis(Component):
    protein: Stock
    rate: Parameter
    produce: Flow


class Degradation(Component):
    protein: Stock
    rate: Parameter
    degrade: Flow


def synthesis(stock: Stock, rate: Quantity, *, source: str) -> Synthesis:
    """Supply active protein in U/T, lumping translation, arrival and maturation."""
    if rate.unit != U / T:
        raise ValueError("Expected protein supply in U/T")

    # Bind the default to this stock. Each instance has its own overridable rate.
    initial, evidence = rate, source

    class Supply(Synthesis):
        source = evidence
        protein: Stock = reads_amount(U)
        rate: Parameter = parameter(initial, nonnegative=True)
        produce: Flow = flow(
            source=external("implicit_protein_supply"), target=protein,
            rate=rate, publish_total=True,
        )

    return Supply(protein=stock).named("synthesis_" + stock.key.replace(".", "_"))


def degradation(stock: Stock, rate: Quantity, *, source: str) -> Degradation:
    """First-order retirement, in 1/T. Leave fragment recycling outside this boundary."""
    if rate.unit != (1 / T).unit:
        raise ValueError("Expected a first-order loss in 1/T")

    initial, evidence = rate, source

    class Loss(Degradation):
        source = evidence
        protein: Stock = reads_amount(U)
        rate: Parameter = parameter(initial, nonnegative=True)
        degrade: Flow = flow(
            source=protein, target=external("protein_fragments"),
            rate=rate * protein, publish_total=True,
        )

    return Loss(protein=stock).named("degradation_" + stock.key.replace(".", "_"))


def check_owners(parts: Iterable[Component]) -> None:
    """A translated product cannot also have an implicit supply.

    Binding, transport, catalysis and dissociation are distinct from birth
    and retirement. Do not count all incoming or outgoing flows as turnover.

    One protein may be translated from several messages, or from one message
    in several states, such as two transcript forms or a bound and a free
    cohort. Each is an explicit path with its own message, so several
    translations of one product are allowed. An effective supply beside any
    of them, two effective supplies, and two losses are still refused.
    """
    from runs.contributions.translation import Translation

    owners: set[tuple[str, str]] = set()
    translated: set[str] = set()
    for part in parts:
        if isinstance(part, Translation):
            if ("synthesis", part.product.key) in owners:
                raise ValueError(f"Duplicate synthesis for {part.product.key}")
            translated.add(part.product.key)
            continue
        if isinstance(part, Synthesis):
            role, stock = "synthesis", part.protein
        elif isinstance(part, Degradation):
            role, stock = "degradation", part.protein
        else:
            continue
        if (role, stock.key) in owners or (role == "synthesis" and stock.key in translated):
            raise ValueError(f"Duplicate {role} for {stock.key}")
        owners.add((role, stock.key))
