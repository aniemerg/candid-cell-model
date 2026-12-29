"""SMAD3:SMAD4 and AP-1 together switch on a c-Jun message.

R-HSA-9736992 names the JUNB promoter. Its one reference, PMID
10022869 (Mol Cell Biol 1999), studied the proximal c-Jun promoter:
a Smad3-Smad4 site and an AP-1 site 120 bp apart, each binding its
complex independently, with loss of either abolishing or severely
reducing the TGF-beta response. Follow the measured gene. JUNB has
no stock here and its promoter is left out, unknown and not zero.
The abstract gives no rate, fold change or cell type.

c-Jun had no source. Its accessible nuclear pool was an optional
pulse drawn by COP1, Fra-1, FOSL2 and others. Add one c-Jun
template that is productive only with both complexes in place, the
simplest reading of the nonadditive mutants. Collapse the two
independent contacts into one joint occupancy and give singly
occupied templates no output. Use the 2:1 SMAD3:SMAD4 trimer and
the existing Fra-1:c-Jun pair as the AP-1 unit. Other AP-1 dimers
are not resolved. Rates, residence and template weight are borrowed.

Compare a TGFBR1 pulse with and without a seeded AP-1 pair. Without
any c-Jun the loop cannot start, so the trimer alone gives nothing.
New c-Jun returns to the accessible pool, where Fra-1 pairing
competes with COP1 tagging, closing a positive loop limited by free
Fra-1 and trimer. Each occupied template holds one trimer and one
Fra-1:c-Jun pair. One protein per completed translation on shared
ribosomes. Loss stays with COP1. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_notch4_ap1 import pair as ap1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l09_cop1 import client as jun
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class JointOccupancy(Component):
    source = (
        "PMID 10022869 for the requirement of both sites. Assume 1/(U² T) joint "
        "capture at unit inputs and 2 T residence. Both complexes return intact."
    )
    smad: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * smad * partner * vacant,
                 per_cycle=[spend(1, smad), spend(1, partner), move(1, vacant, occupied)])
    leave = cycle(rate=off * occupied,
                  per_cycle=[form(1, smad), form(1, partner), move(1, occupied, vacant)])


class JunOutput(MNTTemplate):
    source = "PMID 10022869 for direction only. Borrow the small Pol II completion share and rapid export."


site, occupied = (cell.stock(nucleus, key, U) for key in ("jun_promoter", "jun_promoter_smad3_smad4_ap1"))
message, inactive, engaged = (
    cell.stock(cytosol, "jun_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
parts: tuple[Component, ...] = (
    JointOccupancy(smad=trimer, partner=ap1, vacant=site, occupied=occupied).named("l07_jun_smad3_ap1_occupancy"),
    JunOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=occupied, message=message).named("l07_jun_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_jun_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=jun).named("l07_translate_jun"),
    # Joint SMAD and AP-1 occupancy here and phospho-c-Jun (l04_jnk_nuclear) both draw the promoter.
    RemodelerAccess(pool=site).named("l07_jun_promoter_access"),
)
# Borrow the 0.001 U template weight of other single promoters.
start: dict[Stock, Quantity] = {site: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U}
