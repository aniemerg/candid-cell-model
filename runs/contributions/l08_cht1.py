"""Optional cholinergic choline pulse. No release or receptor activity.

Q9GZV3 rows 672475 and 672478. Human CHT1 structures (PMC11589582)
resolve two Na+ sites and one Cl- site. Adopt the proposed 2:1:1 cycle
for a short forward-biased pulse under permissive membrane potential.
Ion-binding numbers need not imply obligatory stoichiometry in vivo.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l06_chkb import choline
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CholineEntry(Component):
    source = (
        "SLC5A7. Assume independent occupancy and 1/T maximum per carrier. "
        "Use CHKB's 1 U choline scale and l06_slc6a14 ion scales. "
        "PMID 17144655 human ChAT complexes support direct acetyl transfer. "
        "Assume 1 T reaction time at unit ChAT and donor at low load."
    )
    transporter: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    cl_out: Stock = reads_amount(U)
    cl_in: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _sodium = na_out / (na_out + 1 * U)
    uptake = cycle(
        rate=turnover * transporter * outside / (outside + 1 * U)
        * _sodium * _sodium * cl_out / (cl_out + 1 * U),
        per_cycle=[move(1, outside, internal), move(2, na_out, na_in), move(1, cl_out, cl_in)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=activity * enzyme * internal * acetyl,
        per_cycle=[move(1, internal, product), move(1, acetyl, free)],
        publish_extent=True,
    )


outside = cell.stock(cytosol, "choline_outside", U)
carrier = cell.stock(cytosol, "surface_slc5a7", U)
chat = cell.stock(cytosol, "active_chat", U)
acetylcholine = cell.stock(cytosol, "acetylcholine", U)
transport = CholineEntry(
    transporter=carrier, outside=outside, internal=choline, na_out=sodium_out, na_in=sodium_in,
    cl_out=chloride_out, cl_in=chloride_in, enzyme=chat, product=acetylcholine,
    acetyl=donor, free=coa,
)
parts: tuple[Component, ...] = (
    transport,
    *(p for s in (chat, carrier) for p in (
        synthesis(s, 0 * U / T, source="No sustained replacement in the added pulse."),
        degradation(s, 0.1 / T, source="Assume 10 T mean lifetime as for SLC6A14."),
    )),
)
# Seed 1 U each outside, carrier and chat. Matrix uptake and choline
# kinases compete through the existing l03_slc25a48 allocation.
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, carrier, chat, acetylcholine)}
