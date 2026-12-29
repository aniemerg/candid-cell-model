"""Resolve the ASH2L limiting step before RAD assembly.

Q9UBL3. PMC2782018 Tables 1-2, sedimentation of purified human
MLL1 core subunits, reports dimeric DPY30 and one ASH2L bound per
dimer. Resolve the shared l07_rbbp5 complement without introducing
an alternative writer or changing preassembled KMT2 supply.

At equal DPY30 dimers and RBBP5 compare zero and one U extra ASH2L
with WDR5 and KMT2A chains available. Follow RAD, KMT2A recovery,
H3K4me1 and SAM consumption. Each complement, RAD or downstream
WRAD carries one ASH2L and two DPY30. Use closed soluble cohorts
on this assembly interval. Intact complex turnover stays upstream.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rbbp5 import RadAssembly, complement
from runs.nuclear_inventory import cell, nucleus


class AshDocking(RadAssembly):
    source = (
        "PMC2782018 Table 2. Kd 100 nM, koff 9.7e-6/s. Preserve "
        "the ratio to RBBP5-ASH2L koff 4.4e-4/s normalized to "
        "0.05/T in l07_rbbp5. Assume 1 U locally represents 1 µM "
        "for both binary affinities. No absolute T calibration."
    )


ash = cell.stock(nucleus, "free_ash2l", U)
dimer = cell.stock(nucleus, "free_dpy30_dimer", U)
parts: tuple[Component, ...] = (
    AshDocking(subunit=ash, complement=dimer, assembled=complement,
               midpoint=0.1 * U, off=(0.05 * 9.7e-6 / 4.4e-4) / T),
    RemodelerAccess(pool=complement).named("ash2l_dpy30_access"),
)
start: dict[Stock, Quantity] = {ash: 0 * U, dimer: 0 * U}
