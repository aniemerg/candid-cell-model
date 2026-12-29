"""CPX-2525. Give free MondoA (MLXIP) a supply and a loss, so the
MLXIP:MLX complex has two expressed partners instead of one.

Which partner limits the complex. l03_mlxip already pairs free_mondoa with
available_mlx_gamma, allots two MLX per tandem unit, opens the TXNIP
promoter conditionally on glucose-6-phosphate, transcribes TXNIP and lets
TXNIP internalize surface GLUT1. But free_mondoa starts at 0 U with no
source and no loss: its own comparison varies MondoA by hand, so MLX was
the only partner whose abundance the cell produced. This file makes MondoA
an expressed partner with one owner for each process, which is what the
annotated complex needs: whichever of MondoA and MLX-gamma is scarcer now
limits the pair, and both are produced inside the cell.

What another component sees. MondoA supply raises mondoa_mlx, the tandem
unit pool, occupied TXNIP promoter, txnip_mrna, active TXNIP and GLUT1
internalization, all already owned by l03_mlxip, and it lowers free
MLX-gamma, which ChREBP (l04_mlx, l04_mlxipl and the l07_chrebp_* set),
MXD4:MLX (l04b_mxd4_mlx) and MNT:MLX (l04b_mnt_mlx) all draw from the same
pool under its single mlx_gamma_partner_access policy. Stopping supply lets
existing pairs release and hands MLX back to those partners. The TXNIP arm
stays conditional on cell state as before: without glucose-6-phosphate the
tandem units do not open the promoter however much MondoA is supplied.

Evidence.
- PMID 11073985 (Billin et al., Mol Cell Biol 2000) measured MondoA as a
  bHLH-Zip activator that requires heterodimerization with MLX, which is
  why MondoA abundance, not a MondoA homodimer, is what this file supplies.
- PMID 24384812 (Conacci-Sorrell et al., Cold Spring Harb Perspect Med
  2014) is a review of the extended MYC/MAX/MLX network, cited for context
  only; no rate here comes from it.
- The pairing, the tandem allotment, the TXNIP promoter, its glucose
  condition and the GLUT1 route stay as owned by l03_mlxip and are not
  touched. MLX-gamma keeps its declaration in l04_mlx and its one access
  policy in l03_mlxip.

Measured, borrowed, assumed. The requirement for MLX heterodimerization is
measured in human cells. Both numbers here are assumed, not measured: an
effective supply of 0.05 U/T stands in for MLXIP transcription,
translation, folding and nuclear entry, which this cell does not model for
this gene, and 0.1/T first-order loss is the 10 T free-factor lifetime used
elsewhere here, including TXNIP's own loss in l03_mlxip. Together they
imply a 0.5 U steady state, a scale chosen to be comparable with the other
free nuclear factors rather than a copy number; the packet's hepatocyte
abundance and half-life rows are for POLR2B and POLR2C, not MLXIP, and are
not borrowed for it. MLX-bound MondoA is exempt from the loss while paired,
as for other paired factors here. MondoA's mitochondrial outer-membrane
localization and its glucose-dependent nuclear translocation are not
represented: the supply delivers nuclear-competent MondoA directly, which
is what the single effective rate absorbs, and the glucose dependence of
the output stays where l03_mlxip puts it, on the promoter step.

Illustrative, not a prediction, and untested: no run has exercised it.
Compare MondoA supply present and stopped for free_mondoa, mondoa_mlx, the
tandem units, txnip_mrna, surface GLUT1, and the MLX-gamma left for ChREBP,
MXD4 and MNT.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_mlxip import factor as mondoa
from runs.protein_turnover import degradation, synthesis

# No new stock: free_mondoa keeps its declaration and starting amount in
# l03_mlxip. This file owns only its synthesis and its degradation, one
# owner each, which nothing else supplies.
parts: tuple[Component, ...] = (
    synthesis(mondoa, 0.05 * U / T, source=(
        "Assumed effective supply of nuclear-competent MondoA, standing in "
        "for MLXIP transcription, translation, folding and glucose-dependent "
        "nuclear entry, none of which this cell models. Not a measured rate.")),
    degradation(mondoa, 0.1 / T, source=(
        "Assume the 10 T free lifetime other free nuclear factors here use, "
        "including TXNIP in l03_mlxip. MLX-bound MondoA is exempt while "
        "paired.")),
)
start: dict[Stock, Quantity] = {}
