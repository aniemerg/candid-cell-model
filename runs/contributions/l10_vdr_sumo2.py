"""R-HSA-4546387. PIAS4 holds apo-VDR in a SUMO2-modified form.

At a fixed calcitriol pulse compare calcitriol-VDR and VDR-RXRB pairing
in l05_vdr, and the RXRB left for THRB and RARB, with and without
charged SUMO2 donor. The modified receptor is the apo form. It cannot
take ligand or RXRB until the tag is removed, and calcitriol speeds
that removal. Each mark discharges one SUMO2-UBC9 shared with the RXRA,
RARA and passenger routes. PIAS4 is the catalyst and is retained. Each
held unit counts one VDR and one SUMO2. Removal returns mature SUMO2.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_vdr import calcitriol, receptor
from runs.contributions.l09_arf import free as ubc9
from runs.contributions.l09_pias4 import active as pias4
from runs.contributions.l10_senp import senp1
from runs.contributions.l10_sumo2 import charged, mature
from runs.nuclear_inventory import cell, nucleus


class ApoReceptorSumoylation(Component):
    source = (
        "Reactome R-HSA-4546387, P11473 with Q8N2W9. Jena et al. 2012 "
        "J Steroid Biochem Mol Biol 132:24 (PMID 22564762), transfected "
        "cells: PIAS4 binds VDR and facilitates its SUMO2 modification, "
        "preferentially on the apo form and reversed on ligand binding. "
        "PIAS4 represses CYP24A1 and CYP3A4 responses only with an "
        "intact SUMO ligase function. No site, stoichiometry or rate "
        "is reported. "
        "Borrowed: the l09_pias4 1/(U² T) transfer, the l10_rxra "
        "0.5/(U T) editing scale, and 0.5 U as the calcitriol midpoint "
        "from the l05_vdr 2 T residence over its 1/(U T) association. "
        "Assumed: one SUMO2 per receptor, only free apo-VDR is a "
        "substrate, the modified form binds neither ligand nor RXRB, "
        "and removal runs at a tenth of the editing scale without "
        "calcitriol, rising hyperbolically to the full scale. The "
        "protease is not identified. SENP1 stands in. Calcitriol is "
        "read, not consumed."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    editing = parameter(0.5 / (U * T), nonnegative=True)
    basal = parameter(0.1, nonnegative=True)
    half_ligand = parameter(0.5 * U, within=(0.001, 1000))
    mark = cycle(
        rate=transfer * ligase * donor * client,
        per_cycle=[move(1, client, held), move(1, donor, discharged)], publish_extent=True,
    )
    restore = cycle(
        rate=editing * editor * held * (basal + (1 - basal) * ligand / (half_ligand + ligand)),
        per_cycle=[move(1, held, client), form(1, tag)], publish_extent=True,
    )


held = cell.stock(nucleus, "sumo2_apo_vdr", U)
route = ApoReceptorSumoylation(
    ligase=pias4, donor=charged, discharged=ubc9, client=receptor, held=held,
    ligand=calcitriol, editor=senp1, tag=mature,
).named("l10_pias4_vdr_sumo2")
# PIAS4 and SENP1 supply and loss stay with l09_pias4 and l10_senp. The free
# VDR policy is in l05_vdr, where ligation also draws on it.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {held: 0 * U}
