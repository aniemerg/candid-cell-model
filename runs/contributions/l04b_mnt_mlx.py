"""CPX-2521. MNT:MLX ties the MNT autorepression loop to the MLX pool.

Which partner limits the complex. Both are already limited here, and the
complex couples them. Free MNT (free_mnt) is made by MNT translation in
l04_mnt and spent on MNT:MAX, which represses the MNT promoter itself;
free MLX-gamma (available_mlx_gamma, l04_mlx) is spent by ChREBP, by the
MLXIP pairing of l03_mlxip and by the MXD4 pairing of l04b_mxd4_mlx. This
file adds the annotated MNT:MLX heterodimer on the same two pools, with no
new factor invented: whichever of the two is scarcer limits it.

What another component sees, both ways. MNT taken into MNT:MLX is MNT not
available for MNT:MAX, so the mnt_max dimer and repressed_mnt_promoter fall
and the free MNT promoter share, mnt_mrna and MNT translation rise: the
autorepression loop in l04_mnt is relieved from outside itself for the
first time. In the other direction, MLX-gamma captured here is withheld
from mlx_gamma_chrebp, its tandem E-box units and the SLC2A5, PKLR, ACACA,
ACACB, ACLY, AGPAT1 and FASN promoters those units serve. The effect is
conditional on both states: with no free MNT nothing is captured and ChREBP
keeps its partner; with no MLX the MNT loop is unchanged. Material is
accounted on both sides, one MNT and one MLX-gamma spent into each unit and
returned on release; nothing is created and no promoter is duplicated.

Evidence.
- PMID 10593926 (Meroni et al., J Biol Chem 1999) measured MLX as a
  Max-like bHLHZip protein that heterodimerizes with the Mad/MXD/MNT
  repressor family in human cells; this is the measured basis for the
  pairing, and the same surface serves the partners below.
- PMID 11073985 (Billin et al., Mol Cell Biol 2000) measured the activating
  branch of the same network, MondoA:MLX, establishing that one MLX pool is
  shared between activating and repressing partners. That shared pool is
  what makes this a competition rather than an isolated dimer.
- Complex Portal CPX-2521 (ECO:0005546) is the annotation for the MNT-MLX
  complex itself. MNT, MAX, the MNT promoter and its autorepression stay as
  owned by l04_mnt; MLX-gamma, ChREBP and the tandem units stay as owned by
  l04_mlx, l04_mlxipl and the l07_chrebp_* modules.

Measured, borrowed, assumed. The heterodimer and the shared MLX surface are
measured; relative affinities among MLX partners, and between MNT:MAX and
MNT:MLX, are not represented. The 1/(U T) capture and the CapPartner
residence are borrowed unchanged from mlx_chrebp and mnt_max, so this file
changes which partner is present rather than how tightly it binds, and a
measured differential affinity should replace that first. No new stock
starting amount is introduced beyond the empty complex: both inputs come
from pools that already have one declaration, one starting amount and one
access policy in their owners' files (free MNT through the proportional
turnover_access share inside MNTRepression, MLX-gamma through the
mlx_gamma_partner_access policy in l03_mlxip). Phosphorylation, glucose-dependent
MondoA/ChREBP nuclear entry and any MNT-specific corepressor are not
represented; abundance alone drives the exchange here.

Illustrative, not a prediction, and untested: no run has exercised it.
Compare matched MLX-gamma with and without free MNT for MNT:MLX, mnt_max,
repressed_mnt_promoter, mnt_mrna, mlx_gamma_chrebp and SLC2A5 message.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_mlx import mlx
from runs.contributions.l04_mnt import mnt
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus

# One new stock, owned here: the MNT:MLX repressor unit. Both inputs keep
# their declarations, starting amounts and access policies in l04_mnt and
# l04_mlx.
pair = cell.stock(nucleus, "mnt_mlx_gamma", U)

parts: tuple[Component, ...] = (
    # Match the MNT:MAX and MLX:ChREBP unit capture and residence, so the
    # competing partners differ in abundance only, not in assumed affinity.
    CapPartner(cap=mlx, partner=mnt, occupied=pair,
               association=1 / (U * T)).named("l04b_mnt_mlx_pairing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
