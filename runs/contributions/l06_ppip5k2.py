"""Trace the shared 5-IP7 pulse into the 1,5-IP8 branch.

Vary PPIP5K2 kinase activity with phosphatase activity preserved. Follow
XPR1 export and GAPDH use of cytosolic phosphate. One ATP becomes ADP
per forward event. Hydrolysis returns phosphate without regenerating ATP.
Keep l12_ip6k2's triphosphate isomer separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nudt4 import ip7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IP8ExportSignal(Component):
    source = (
        "O43314 row 42325 (TAS). PMC9847636 supports bifunctional "
        "PPIP5K2 with phosphate-sensitive hydrolysis. PMC7035621 human "
        "cell phosphate efflux supports 1,5-IP8 activation of XPR1. "
        "Resolve the signal-dependent export increment only. Assume "
        "half inhibition at 1 U phosphate, half activation at 0.1 U IP8 "
        "and rapid signal dissociation. Synthetic kinase turnover matches "
        "IP6K2 at unit ATP. Hydrolysis competes on a 1 T timescale."
    )
    enzyme: Stock = reads_amount(U)
    exporter: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    kinase = parameter(1 / (U * U * T), nonnegative=True)
    phosphatase = parameter(1 / (U * T), nonnegative=True)
    transport = parameter(0.5 / (U * T), nonnegative=True)
    activate = cycle(rate=kinase * enzyme * seven * atp,
                     per_cycle=[spend(1, seven), spend(1, atp), form(1, eight), form(1, adp)],
                     publish_extent=True)
    hydrolyze = cycle(rate=phosphatase * enzyme * eight * (1 * U) / (pi + 1 * U),
                      per_cycle=[spend(1, eight), form(1, seven), form(1, pi)],
                      publish_extent=True)
    export = flow(source=pi, target=outside,
                  rate=transport * exporter * pi * eight / (eight + 0.1 * U), publish_total=True)


enzyme = cell.stock(cytosol, "active_ppip5k2", U)
xpr1 = cell.stock(cytosol, "surface_xpr1", U)
ip8 = cell.stock(cytosol, "one_five_ip8", U)
route = IP8ExportSignal(
    enzyme=enzyme, exporter=xpr1, seven=ip7, eight=ip8,
    atp=atp_c, adp=adp_c, pi=phosphate_c, outside=phosphate,
)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(e, 0.1 * U / T, source="Assume balanced delivery at 1 U active protein.")
      for e in (enzyme, xpr1)),
    *(degradation(e, 0.1 / T, source="Borrow IP6K2 model lifetime.") for e in (enzyme, xpr1)),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, xpr1: 1 * U, ip8: 0 * U}


# PPIP5K2 (UniProt O43314, RHEA:37459) supplies the cytosol pool read by IP8ExportSignal.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PPIP5K2", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
