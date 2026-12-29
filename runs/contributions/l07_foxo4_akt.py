"""Insulin acts upstream of an AKT2-dependent FOXO4 branch.

OPM-P01308-P98177. Obsil et al., Biochemistry 42, 15264 (2003),
FOXO4 fragment and 14-3-3ζ binding studies, support dual T28 and
S193 marking by PKB for stable binding. Use AKT2 downstream of the
shared INSR pathway as a conditional isoform choice. Track one
intermediate, order unspecified. Exclude other sites. Assume rapid
exchange with the YWHAZ pool as for MITF and ignore weak binding
by singly marked chains.

At matched FOXO4 compare active AKT2 pulses with equal JNK.
Commit a separate fraction to cytosolic retention during this
short window. Ignore reset, mixed JNK/AKT marking and loss.
The reduced nuclear input for CAT can coincide with reduced
FOXO3 export as YWHAZ becomes limiting. Each intermediate holds
one FOXO4. Count one phosphate in single, two in dual and held,
one YWHAZ unit in held. One ATP returns one ADP per transfer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l05_mitf_ywha import AdapterBinding
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rala_foxo4 import fox
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Foxo4Mark(CadherinTailTransfer):
    source = "Assume equal 1/(U T) AKT2 transfer and 1 U ATP midpoint as for GATA2."


single, dual, held = (cell.stock(cytosol, label, U) for label in
                      ("foxo4_akt_one", "foxo4_pt28_ps193", "foxo4_pt28_ps193_ywhaz"))
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=fox).named("foxo4_cytosolic_access"),
    Foxo4Mark(kinase=akt2, before=fox, after=single, atp=atp_c, adp=adp_c).named("foxo4_akt_first"),
    Foxo4Mark(kinase=akt2, before=single, after=dual, atp=atp_c, adp=adp_c).named("foxo4_akt_second"),
    AdapterBinding(factor=dual, vacant=ywhaz, bound=held).named("foxo4_ywhaz"),
)
start: dict[Stock, Quantity] = {single: 0 * U, dual: 0 * U, held: 0 * U}
