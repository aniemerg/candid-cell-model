"""Sterol-sensitive initiation on the existing hepatic FASN template.

R-HSA-2426148 and PMID 10759542 (human FASN promoter I) support
NF-Y and Sp1 cooperation with SREBP. Collapse the paired SRE region
to one effective dimer contact. Treat SREBP1a/c as interchangeable
and assembly as concerted. Alternative use of the USF1 allocation
limits initiation without requiring overlapping physical footprints.

At fixed 0.001 U hepatic promoter compare mature nuclear SREBP1
with and without NF-Y. Only complete complexes raise the inducible
message serving apo dimer supply and palmitate synthesis. Count
one trimer, one Sp1, two mature chains and one template per complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_med17 as f, transcription as tx
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_srebp1_release import active
from runs.nuclear_inventory import cell, nucleus


class FasnSterol(Component):
    source = "Assume LDLR-like unit-input encounter in 1 T and 2 T residence, no measured affinity."
    factor: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    sp: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * U * U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * factor * factor * y * sp * vacant,
                 per_cycle=[spend(2, factor), spend(1, y), spend(1, sp), move(1, vacant, occupied)])
    release = cycle(rate=off * occupied,
                    per_cycle=[form(2, factor), form(1, y), form(1, sp), move(1, occupied, vacant)])


bound = cell.stock(nucleus, "fasn_usf1_srebp1_nfy_sp1", U)
start: dict[Stock, Quantity] = {bound: 0 * U}
parts: tuple[Component, ...] = (
    FasnSterol(factor=active, y=trimer, sp=sp1, vacant=f.site, occupied=bound),
    f.MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=bound, message=f.message).named("sterol_fasn_output"),
)
