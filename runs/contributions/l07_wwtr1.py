"""Q9GZV5. PMID 18568018 reports TAZ association with heteromeric
Smad complexes, nuclear accumulation and response-element occupancy.
Select the SMAD2 arm and a competent nuclear WWTR1 pulse in a
permissive TGF-beta context. Model extra retention after import
without assigning a measured TAZ dependence to the 3TP-like reporter.

At fixed RBPMS vary TAZ. A retained complex must release TAZ before
return or PPM1A reset. It can still occupy the same reporter slot.
Assume equal transcription per bound site and mutually exclusive
binding with SKI/SKIL. Count each retained and engaged complex as
one WWTR1, one SMAD2, two phosphate equivalents and one SMAD4.
The engaged state also holds one reporter slot. No new Pol II weight.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_rbpms as r, transcription as tx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TazContact(NucleosomeContact):
    source = "PMID 18568018. Assume 1/(U T) capture and 2 T residence matching SMAD2 transport."


taz, retained, engaged = (
    cell.stock(nucleus, name, U) for name in
    ("available_nuclear_wwtr1", "wwtr1_smad2_smad4", "wwtr1_smad_reporter")
)
parts: tuple[Component, ...] = (
    TazContact(reader=taz, free=r.imported, bound=retained),
    # SMAD capture here and the TBX5 complex of l07_tbx5_taz_pcaf both
    # draw free nuclear TAZ, so its one policy sits here with the owner.
    RemodelerAccess(pool=taz).named("available_nuclear_wwtr1_access"),
    RemodelerAccess(pool=retained).named("wwtr1_smad_access"),
    RemodelerAccess(pool=r.vacant).named("smad_reporter_vacant_access"),
    r.ReporterBinding(free=retained, vacant=r.vacant, bound=engaged,
                      opened=ac.opened, closed=ac.closed).named("wwtr1_response_site"),
    r.ReporterOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=engaged, message=r.message).named("wwtr1_reporter_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (taz, retained, engaged)}
