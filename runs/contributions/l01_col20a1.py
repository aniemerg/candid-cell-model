"""Optional ER pulse of assembly-competent collagen XX chains.

R03 CPX-1761 roster Q9P218(3), inferred ECO:0005547. The original
alpha1(XX) study (JBC PII S0021925820786138, chicken) supports a
short FACIT-like chain. Use the inferred human homotrimer without
assuming a specific matrix ligand or mixing chains with collagen IV.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenXXAssembly(Component):
    source = (
        "CPX-1761 Complex assembly. Use effective first-order folding "
        "of locally grouped chains, with one mature trimer per three "
        "chains. Assume a 1 T mean delay comparable to COPII capture "
        "at unit availability. No explicit hydroxylation or misfolding."
    )
    chains: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    folding = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=folding * chains / 3,
        per_cycle=[spend(3, chains), form(1, assembled)], publish_extent=True,
    )


chains = cell.stock(cytosol, "er_col20a1_chains", U)
trimer = cell.stock(cytosol, "er_collagen_xx", U)
loaded = cell.stock(cytosol, "copii_collagen_xx", U)
outbound = cell.stock(cytosol, "outbound_collagen_xx", U)
golgi = cell.stock(cytosol, "golgi_collagen_xx", U)
assembly = CollagenXXAssembly(chains=chains, assembled=trimer)
# As in l03_collagen_iv, one occupied coat slot represents transport
# capacity for one trimer. Carrier geometry and Golgi exit are unresolved.
transport = coat.Budding(
    cargo=trimer, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("export_collagen_xx")
parts: tuple[Component, ...] = (assembly, transport)
# Add 3 U chains for a maximum of 1 U across all four trimer states.
start: dict[Stock, Quantity] = {s: 0 * U for s in (chains, trimer, loaded, outbound, golgi)}
