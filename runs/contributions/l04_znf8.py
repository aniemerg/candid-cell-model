"""PMID 12370310. Mouse Znf8-Smad1 interaction and suppression
of BMP-responsive reporter activity motivate an optional human
ZNF8 pulse. Select a compatible receptor-activated SMAD1 footprint
and test the repression hypothesis at ID1. Specific occupancy at
human ID1 and exclusion of the SKOR2 complex remain assumptions.
No parallel effect on the SMAD9 contribution is assigned.

Vary ZNF8 at equal SMAD1 and SMAD9 inputs. Follow residual ID1
output and E47 occupancy. Each masked state reserves one site,
two SMAD1 with four phosphates, one SMAD4 and one ZNF8 until
release. l04_skor2 owns allocation of the occupied footprint.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_smad9_id1 import first
from runs.contributions.l07_skor1 import SkorContact
from runs.nuclear_inventory import cell, nucleus


class Znf8Binding(SkorContact):
    source = "Borrow SKOR1 unit encounter 1/(U T) and 2 T dwell on the trimer."


free = cell.stock(nucleus, "free_znf8", U)
masked = cell.stock(nucleus, "id1_smad1_4_znf8", U)
parts: tuple[Component, ...] = (Znf8Binding(reader=free, free=first, bound=masked),)
start: dict[Stock, Quantity] = {free: 0 * U, masked: 0 * U}
