"""R-HSA-8932276, PMID 22948820. PMID 37456834 structures
support access to monomeric p97. Resolve an optional preassembly
pulse only. Move six chains per withheld unloaded ring into bare.
Existing mature rings never reenter this window. Assume a single
retained writer through successive transfers, with early release
allowed at each intermediate. Rapid nucleocytosolic donor exchange.

Compare SAM draw and ring arrival for UFD1 at equal chain input.
Count free and bound chains plus six per delivered ring. Each
transfer produces one SAH, three per completed K315me3 chain.
Pool released chains for mixed rings, with no assumed ATPase change.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class K315Transfer(Component):
    source = "Borrow METTL22 0.5/T per bound writer and 1 U SAM half-scale. Buffer protons."
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(rate=k * before * donor / (1 * U + donor),
                     per_cycle=[move(1, before, after), move(1, donor, spent)], publish_extent=True)


class VcpCommit(Component):
    source = "Assume 1 T mean free-chain encounter window like KIN17."
    chain: Stock = reads_amount(U)
    pool: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    commit = flow(source=chain, target=pool, rate=k * chain, publish_total=True)


class RingAssembly(Component):
    source = "Assume 1 T assembly time after commitment, folding and nucleotide loading implicit."
    chain: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=k * chain / 6, per_cycle=[spend(6, chain), form(1, ring)], publish_extent=True)


active = cell.stock(cytosol, "free_vcpkmt", U)
pool = cell.stock(cytosol, "assembly_committed_vcp", U)
free = tuple(cell.stock(cytosol, f"vcp_k315me{i}", U) for i in range(4))
held = tuple(cell.stock(cytosol, f"vcpkmt_k315me{i}", U) for i in range(4))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional writer pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T motor lifetime for free writer."),
    *(Access(pool=x).named(f"vcpkmt_access_{i}") for i, x in enumerate((active, *free, *held[:3]))),
    # Borrow 2/(U T) and 0.5/T exchange, including reversible product binding.
    *(CapPartner(cap=active, partner=x, occupied=held[i]).named(f"vcpkmt_bind_{i}") for i, x in enumerate(free)),
    *(K315Transfer(before=held[i], after=held[i+1], donor=sam, spent=sah).named(f"k315_step_{i}")
      for i in range(3)),
    *(VcpCommit(chain=x, pool=pool).named(f"vcp_commit_{i}") for i, x in enumerate(free)),
    RingAssembly(chain=pool, ring=hexamer).named("vcpkmt_ringassembly"),
)
start: dict[Stock, Quantity] = {x: 0 * U for x in (active, pool, *free, *held)}
