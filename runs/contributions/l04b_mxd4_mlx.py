"""CPX-2520. MXD4:MLX competes with ChREBP for free MLX-gamma.

Which partner limits the complex. MLX, not MXD4. l04_mlx already declares
available_mlx_gamma and pairs it 1:1 with free MLXIPL (ChREBP) into
mlx_gamma_chrebp, which TandemAllotment converts into the tandem E-box
units that l04_mlxipl and the l07_chrebp_* modules spend on the SLC2A5,
PKLR, ACACA, ACACB, ACLY, AGPAT1 and FASN promoters. MXD4 was absent from
this cell. Adding it puts a second dimerization partner on the same limited
MLX pool, so every MLX-gamma captured as MXD4:MLX is one not available to
ChREBP.

What another component sees. Raising MXD4 lowers mlx_gamma_chrebp, the
tandem unit pool, promoter occupancy at those genes and their transcripts,
which the existing modules carry on into GLUT5, pyruvate kinase and the
lipogenic enzymes. The effect is conditional on ChREBP state: with no free
MLXIPL nothing is displaced because nothing was paired, and with MXD4
supply stopped the pool returns to ChREBP as existing dimers release.
Material is accounted on both sides: one MXD4 and one MLX-gamma are spent
into each MXD4:MLX unit and returned when it releases, and MXD4 is supplied
and lost by its own owner here rather than appearing from nowhere.

Evidence.
- PMID 10593926 (Meroni et al., J Biol Chem 1999) is the measured basis:
  MLX is a Max-like bHLHZip protein that heterodimerizes with the Mad/MXD
  family, MXD4 included, in human cells, so the same MLX surface serves
  both this repressor and the Mondo/ChREBP partners.
- PMID 24384812 (Conacci-Sorrell et al., Cold Spring Harb Perspect Med
  2014) is a review of the MYC/MAX/MXD network; it is cited only for the
  network context, not for any rate here.
- The ChREBP side, its tandem E-box allotment and all affected promoters
  stay as owned by l04_mlx, l04_mlxipl and the l07_chrebp_* modules; none
  is re-declared or re-rated.

Measured, borrowed, assumed. The MXD4-MLX interaction is measured in human
cells; its affinity relative to ChREBP:MLX is not represented, since the
same 1/(U T) capture and the CapPartner residence used for mlx_chrebp are
borrowed unchanged, so this file changes which partner is present, not how
tightly it binds. A measured differential affinity should replace that
first. MXD4 has no translation in this cell, so an effective supply of
0.05 U/T with 0.1/T first-order loss stands in for transcription,
translation, folding and import, matching the 10 T lifetime other free
nuclear factors here use; both numbers are assumed, not measured, and the
steady state they imply (0.5 U) is a scale chosen to be comparable to the
other free factors rather than a copy number. MAX-containing MXD4 complexes
(CPX-7601) are deliberately not added: MAX has no access policy of its own
in l04_mnt, and a second spender there would need that repair first.

Pool policy: available_mlx_gamma already carries one proportional access
policy, the mlx_gamma_partner_access of l03_mlxip, so this file adds a
third spender and no second policy. That policy sits outside l04_mlx, which
declares the pool; leaving it where it is keeps one policy per stock, and
moving it to the declaring file is a tidy-up for whoever touches l03_mlxip
next.

Illustrative, not a prediction, and untested: no run has exercised it.
Compare MXD4 supply present and stopped at matched free MLXIPL for
MXD4:MLX, mlx_gamma_chrebp, the tandem unit pool and SLC2A5 message.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l04_mlx import mlx
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis

# Two new stocks, owned here: free MXD4 and the MXD4:MLX repressor unit.
# available_mlx_gamma keeps its declaration, starting amount and, from this
# change, its access policy in l04_mlx.
mxd4 = cell.stock(nucleus, "available_mxd4", U)
pair = cell.stock(nucleus, "mxd4_mlx_gamma", U)

parts: tuple[Component, ...] = (
    synthesis(mxd4, 0.05 * U / T, source=(
        "Assumed effective supply of nuclear MXD4, standing in for "
        "transcription, translation, folding and import, which this cell "
        "does not model for this gene. Not a measured rate.")),
    degradation(mxd4, 0.1 / T, source=(
        "Assume the 10 T free lifetime other free nuclear factors here use. "
        "MLX-bound MXD4 is exempt while paired.")),
    # Match the MNT:MAX and MLX:ChREBP unit capture and residence, so the
    # two partners differ in abundance only, not in assumed affinity.
    CapPartner(cap=mlx, partner=mxd4, occupied=pair,
               association=1 / (U * T)).named("l04b_mxd4_mlx_pairing"),
)
start: dict[Stock, Quantity] = {mxd4: 0 * U, pair: 0 * U}

parts = (*parts, *shared_draws(mxd4))
