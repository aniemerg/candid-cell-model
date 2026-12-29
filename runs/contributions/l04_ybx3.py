"""P16989, PMID 31189097. Human cell data support stabilization
of SLC7A5 and SLC3A2 mRNAs by YBX3. Resolve a cytosolic cohort
destined for LAT1. Assume one functional YBX3 per message and
unchanged initiation while bound. Aggregate ER processing and
delivery into pairing of one light chain and one CD98. Leave
l08_lat1 optional assembled supply at zero for this route and use
its existing surface loss. Other CD98 clients remain preassembled.

Compare YBX3 pulses at matched RNA and extracellular leucine.
Track glutamine exchange and ribosomes pending completion. Count
YBX3 free and on both messages. Each surface unit accounts for one
chain of each kind through retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_lat1 as lat, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ProtectedSlc(Component):
    source = "Assume half the unbound shortening rate of 0.25/T. Release YBX3 at retirement."
    held: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    loss = parameter(0.125 / T, nonnegative=True)
    retire = cycle(rate=loss * held, per_cycle=[move(1, held, inactive), form(1, reader)])


class LatDelivery(Component):
    source = "Assume 1 T assembly at unit partner, fast relative to surface lifetime 10 T."
    light: Stock = reads_amount(U)
    heavy: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=binding * light * heavy,
                 per_cycle=[spend(1, light), spend(1, heavy), form(1, surface)], publish_extent=True)


free = cell.stock(cytosol, "available_ybx3", U)
parts: tuple[Component, ...] = (Access(pool=free).named("ybx3_access"),)
start: dict[Stock, Quantity] = {free: 0 * U}
chains = {}
for name in ("slc7a5", "slc3a2"):
    rna, held, inactive, busy, protected_busy, chain = (
        cell.stock(cytosol, name + suffix, U) for suffix in (
            "_rna", "_ybx3", "_inactive", "_ribosomes", "_protected_ribosomes", "_lat1_chain",
        )
    )
    chains[name] = chain
    start.update({s: 0 * U for s in (rna, held, inactive, busy, protected_busy, chain)})
    parts += (
        Access(pool=rna).named(name + "_rna_access"),
        Access(pool=held).named(name + "_held_access"),
        Access(pool=chain).named(name + "_chain_access"),
        # Borrow reversible cap-partner timing of 2/(U T) and 0.5/T.
        CapPartner(cap=rna, partner=free, occupied=held).named(name + "_ybx3_binding"),
        ProtectedSlc(held=held, reader=free, inactive=inactive).named(name + "_protected_loss"),
        tr.MessageDecay(message=rna, inactive=inactive).named(name + "_decay"),
        tr.Translation(message=rna, free=tr.free, engaged=busy, product=chain).named(name + "_translate"),
        tr.Translation(message=held, free=tr.free, engaged=protected_busy,
                       product=chain).named(name + "_protected_translate"),
        degradation(chain, 0.1 / T, source="Borrow the paired LAT1 10 T lifetime."),
    )
parts += (LatDelivery(light=chains["slc7a5"], heavy=chains["slc3a2"], surface=lat.active),)
