"""HDAC4 bridges an existing SMRT-HDAC3 cohort to SLC2A4.

P56524 RHEA:58196. PMID 11804585 assigns most associated activity
to the bound class I enzyme. No separate bulk rate for HDAC4 alone.
Diabetes 2012 61:1404, adipocyte and promoter assays, supports HDAC4
repression of GEF/MEF2A output. Select this branch without assuming
HDAC4 alone is required. Assume a joint footprint, complete loss of
the productive increment and the same PP4 shielding as l07_ncor2.
No locus-specific assignment of bulk K27ac.

Supply equal GEF and active SMRT pulses with variable nuclear HDAC4.
One repressed site holds one GEF, MEF2A, HDAC4 and SMRT-HDAC3 each.
The held complex loses access to RARB2, retains its K27 activity and
reduces SLC2A4 transcript supply to shared ribosomes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_pp4 as pp, l07_slc2a4rg as glut
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import synthesis, degradation


class HDAC4Bridge(Component):
    source = (
        "PMID 11804585. Lump complex formation and targeting at 1/T "
        "at unit partners. Borrow 2 T residence from GEF and effective "
        "K27 erasure from free SMRT-HDAC3. Assume buffered water."
    )
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * scaffold * enzyme * promoter,
                 per_cycle=[spend(1, scaffold), spend(1, enzyme), spend(1, promoter), form(1, occupied)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, promoter), form(1, enzyme), form(1, scaffold)])
    erase = cycle(rate=pp.pulse.activity * occupied * substrate,
                  per_cycle=[spend(1, substrate), form(1, product), form(1, acetate)], publish_extent=True)


scaffold = cell.stock(nucleus, "available_hdac4", U)
occupied = cell.stock(nucleus, "slc2a4_hdac4_smrt_hdac3", U)
acetate = cell.stock(nucleus, "hdac4_associated_acetate", U)
start: dict[Stock, Quantity] = {scaffold: 0 * U, occupied: 0 * U, acetate: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(scaffold, 0 * U / T, source="Optional adipocyte nuclear supply including import."),
    degradation(scaffold, 0.1 / T, source="Assume 10 T free lifetime."),
    RemodelerAccess(pool=scaffold).named("hdac4_access"),
    RemodelerAccess(pool=glut.occupied).named("slc2a4_coactivated_access"),
    HDAC4Bridge(scaffold=scaffold, enzyme=pp.hdac3_p, promoter=glut.occupied, occupied=occupied,
                substrate=acetylated, product=unmarked, acetate=acetate),
)
