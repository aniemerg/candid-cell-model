"""Make the optional RORA response a finite one-site hypothesis.

R-HSA-9923006 infers promoter binding from mouse. Sato et al.
(PMID 15312651) support the clock relationship. R-MMU-9926660
distinguishes a single Rora1 E-box from four Rora4 elements.
Select only a Rora1-like footprint when the existing template is
supplied. Human occupancy and isoform weights remain uncertain.

Replace the instantaneous response by a reversible contact with
the same assumed 1 U midpoint. At fixed free competent dimer D,
occupied / total approaches D / (D + 1 U). A pulse now withdraws
D from PER3 before RORA can feed ARNTL. On withdrawal one dimer
returns per vacated template. Free plus occupied stays at the
configured template amount (0 by default, 0.001 U when permissive).
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_rora as r, transcription as tx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nr1d1_load import Nr1d1Output
from runs.nuclear_inventory import cell, nucleus


class RoraCompletion(Nr1d1Output):
    source = "R-HSA-9923006. One completion weight per bound site replaces the effective response."


occupied = cell.stock(nucleus, "rora1_clock_bmal1", U)
original, = (component for component in r.parts if isinstance(component, r.RoraResponse))
parts: tuple[Component, ...] = (
    NucleosomeContact(reader=r.c.clock_bmal1, free=r.template, bound=occupied,
                      release=1 / T).named("rora1_capture"),
    RoraCompletion(direct=original.transcribe, productive=ac.productive, actb=tx.actb_available,
                   aldh2=tx.aldh2_available, occupied=occupied),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
