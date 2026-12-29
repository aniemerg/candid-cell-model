"""Stabilize a surface AMPA cohort while preserving ion conduction.

Q5DX21, PMID 26595655 supports IgSF11 association with AMPA
receptors and postsynaptic stabilization. Transfer to preassembled
GluA1 homotetramers at adhesive contacts with scaffold available.
Assume one synaptic IgSF11 opportunity per channel and defer mobile
receptor marking and endocytosis until release.

Vary available contacts at equal GluA1 and glutamate. Compare PRRT1
loading and calcium delivery. Count held as one receptor tetramer
and one contact. Include held-channel flux alongside mobile and
marked channel flux. Each ion moves directly from the shared bath.
"""
from cellmodel import Component, Quantity, Stock, U, flow, reads_amount
from runs.contributions import l08_gria1 as ampa
from runs.contributions.l02_nrxn2 import TransContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SynapticRetention(TransContact):
    source = "Assume 1/(U T) local encounter and 2 T synaptic residence per encounter."


class RetainedCurrent(Component):
    source = "Match mobile GluA1 permeability and gating to isolate retrieval effects."
    held: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    _gate = ligand / (ampa.channel.midpoint + ligand)
    na = flow(source=na_out, target=na_in,
              rate=ampa.channel.sodium * held * _gate * na_out, publish_total=True)
    ca = flow(source=ca_out, target=ca_in,
              rate=ampa.channel.calcium * held * _gate * (1 + _gate) * ca_out, publish_total=True)


contact = cell.stock(cytosol, "junctional_igsf11", U)
held = cell.stock(cytosol, "igsf11_surface_gria1", U)
parts: tuple[Component, ...] = (
    SynapticRetention(receptor=ampa.surface, sites=contact, occupied=held),
    RetainedCurrent(held=held, ligand=ampa.outside, ca_in=ampa.calcium, ca_out=ampa.bath,
                    na_in=ampa.sodium_in, na_out=ampa.sodium_out),
)
start: dict[Stock, Quantity] = {contact: 0 * U, held: 0 * U}
