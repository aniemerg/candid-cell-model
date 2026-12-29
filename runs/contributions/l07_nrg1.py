"""Shed NRG1 supplies the ERBB3 and ERBB4 contact pools.

Q02297 PMC3060517 reports ADAM17-dependent release in human airway
epithelial cells. Select a surface precursor yielding an accessible
beta ligand, assuming rapid autocrine access. Human structure 3U7U
supports one NRG1 beta per ERBB4 ectodomain. Use receptor-chain
equivalents as in l12_nrg3 with permissive pairing. Compare only
compatible receptor contexts. No assignment of signaling to the stub.

At fixed precursor and ADAM17 vary ERBB4. Follow ERBB3-PI3K docking
and NRG3 receptor availability. ADAM17 capture temporarily reduces
epigen release. Count one stub per shed ligand, including ligand
retained in every receptor state. A captured precursor still holds
one enzyme and has not yet yielded a stub.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_erbb3 import ligand
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_epgn import enzyme
from runs.contributions.l12_nrg3 import NeuregulinContact, receptor, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NrgCapture(BAF45Binding):
    source = "Assume 1/(U T) surface contact and 2 T escape as for NRG3."


class NrgShedding(Component):
    source = "PMC3060517. Assume catalytic delay of 1 T as in furin processing, water buffered."
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=k * held, per_cycle=[move(1, held, stub), form(1, enzyme), form(1, released)],
                publish_extent=True)


class NrgFour(NeuregulinContact):
    source = "3U7U. Borrow NRG3 contact, 2 T dwell and 0.25/T effective single tail mark at unit ATP."


precursor, held, stub, bound, marked = states = tuple(cell.stock(cytosol, key, U) for key in (
    "surface_pro_nrg1", "adam17_pro_nrg1", "nrg1_stub", "nrg1_erbb4", "nrg1_phospho_erbb4",
))
parts: tuple[Component, ...] = (
    NrgCapture(scaffold=enzyme, partner=precursor, assembled=held),
    NrgShedding(held=held, enzyme=enzyme, stub=stub, released=ligand),
    NrgFour(ligand=ligand, receptor=receptor, engaged=bound, marked=marked, donor=atp_c, released=adp_c),
    *(Access(pool=s).named(f"nrg1_access_{i}") for i, s in enumerate((enzyme, held, ligand, receptor))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
