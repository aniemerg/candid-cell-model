"""Redirect one original protein birth through assembly, including grouped sources.

Use the original start and loss of the competent protein. Initial active
amounts are preassembled. Keep the existing sharing policy when one is
already present. Only chain and intermediate losses are added. Incoming
chains have one birth, with the same selection of effective supply or
shared translation as the other expression cohorts.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l09_turnover import Access
from runs.expression_sources import Birth, supply
from runs.oligomerization import Assembly, homomer
from runs.protein_turnover import Synthesis


def assemble_supply(parts: tuple[Component, ...], gene: str, active: Stock, location,
                    steps: tuple[tuple[int, int, int], ...], *, route: str,
                    existing_message: bool, shared: bool, association: Quantity,
                    dissociation: Quantity, occupancy: Quantity, loss: Quantity,
                    source: str) -> tuple[Assembly, Birth]:
    """One completed N-mer contributes N mature chain equivalents."""
    original, = (part for part in parts
                 if isinstance(part, Synthesis) and part.protein.key == active.key)
    assembly = homomer(
        gene, location, active, steps, particles=False,
        association=association, dissociation=dissociation, occupancy=occupancy,
        loss=loss, source=source,
    )
    if shared:
        # Several mature pools already allocate grants to native turnover,
        # temporary occupancy and catalysis. Use that same policy on release.
        additions = tuple(p for p in assembly.parts
                          if not (isinstance(p, Access) and p.pool.key == active.key))
        assembly = Assembly(assembly.chain, additions, assembly.start)
    # Read the synthesis instance rather than rebuilding rate expressions
    # embedded in an inventory loop. The amount is in chain equivalents per T.
    route_birth = supply(gene, assembly.chain, original.rate.value, source=original.source,
                         route=route, existing_message=existing_message)
    kept = tuple(p for part in parts
                 for p in (route_birth.parts if part is original else (part,)))
    birth = Birth((*kept, *assembly.parts), {**route_birth.start, **assembly.start},
                  route_birth.message, route_birth.entry, route_birth.translation)
    return assembly, birth
