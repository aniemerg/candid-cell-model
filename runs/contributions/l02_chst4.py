"""R-HSA-6786012, PMIDs 10330415 and 12855678. Select endothelial
core 2 with a terminal beta1,6-linked GlcNAc. CHST4 transfers sulfate
to O6 before galactosylation. Borrow B4GALT4 use of GlcNAc-6-sulfate
from NCBI Bookshelf NBK593949. Stop at sulfated LacNAc. Do not infer
a mature selectin ligand.

Compete with ordinary core 2 galactosylation before any gastric cap.
Each sulfated chain releases one PAP and retains sulfate through
extension. One UDP per added Gal. Compare PAPS availability to other
Golgi sulfotransferases at fixed GCNT1 input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_b4galt3 import b4galt4
from runs.contributions.l02_chst10 import HNK1Access
from runs.contributions.l02_gal3st1 import Sulfation, paps, pap
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_st3gal1 import core2
from runs.contributions.l12_lactose import GalTransfer, gal
from runs.protein_turnover import degradation, synthesis


class CoreTwoSulfation(Sulfation):
    source = "R-HSA-6786012. Assume GAL3ST1 1/(U² T) activity at low load."


class SulfatedBranchExtension(GalTransfer):
    source = "NBK593949. Assume B4GALT4 1/(U² T) transfer as for the lipid reporter."


active = golgi_stock("active_chst4")
sulfated = golgi_stock("core2_glcnac6s")
extended = golgi_stock("core2_gal_glcnac6s")
parts: tuple[Component, ...] = (
    HNK1Access(available=core2).named("core2_terminal_access"),
    CoreTwoSulfation(active=active, donor=paps, spent=pap, acceptor=core2, product=sulfated),
    SulfatedBranchExtension(active=b4galt4, donor=gal, acceptor=sulfated,
                            product=extended, released=udp),
    synthesis(active, 0 * U / T, source="Optional high endothelial CHST4 cohort."),
    degradation(active, 0.05 / T, source="Borrow 20 T CHST10 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, sulfated: 0 * U, extended: 0 * U}
