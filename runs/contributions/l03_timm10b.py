"""Q9Y5J6 TIMM10B closes the resident TIM9-TIM10-TIM10B hexamer.

Complex Portal CPX-6126 (ECO:0005547, human table line 681) lists
TIMM10 P62072 x3, TIMM10B Q9Y5J6 x1 and TIMM9 Q9Y5J7 x2. Human
mitochondria, PMID 14726512: Tim10b is found only with the membrane
TIM22 complex, while Tim9 and Tim10a also form the 70 kDa carrier
binding hexamer. Human TIM22 cryo-EM, PMID 32901109: this hexamer is
a resident part of the insertase beside TIMM22, TIMM29 and AGK.

The complex carries no ion. What redistributes is the carrier
precursor, from the intermembrane space into the inner membrane at
TIM22. So the hexamer is the small TIM part of the complement that a
new groove needs in l03_timm22. l03_agk pairs it with one AGK first.
Every TIM22 client sees it through free grooves. It draws the same TIMM9:TIMM10 pair units and mature
TIMM10 that l02_timm10 groups into soluble client rings, so more
TIMM10B means fewer new soluble slots for SLC25A20 capture.

In l02_timm10 bookkeeping one hexamer is two pair units, one further
TIMM10 and one TIMM10B. IMS stocks are indexed by matrix. Follow the
final thiol pair through CHCHD4 as in l02_gfer. AGK is debited in
l03_agk. The second TIM9:TIM10 ring of CPX-6124 is not debited, see
l03_agk. Assume permissive membrane potential.

Measured context, not yet mapped to U: primary human hepatocyte TIMM9
7.49e5 copies per cell (Niu et al., PMID 35579278, EV2 Tab3 row 10401).
TIMM10 and TIMM10B have no estimate in that table. That is unknown,
not zero. Non-dividing hepatocyte half-lives of TIMM9 are 237 and 169 h
and of AGK 138 and 134 h (Mathieson et al., PMID 29449567, Data 2 rows
4884 and 128), gene level. At the l03_slc25a13 clock of ten minutes
per T these are about 800 to 1400 T, so the assembled complement gets
no loss of its own here. Groove loss stays with l03_timm22.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gfer import oxidized, reduced
from runs.contributions.l02_timm10 import paired, ten
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Timm10bDocking(Component):
    source = (
        "CPX-6126 stoichiometry 3 TIMM10 : 1 TIMM10B : 2 TIMM9. Borrow the "
        "unit CHCHD4 exchange scale from l02_timm10. Assume 1 U/T hexamer "
        "formation at 2 U pair units and 1 U each of TIMM10 and TIMM10B, "
        "matching soluble ring formation at one full subunit set. The real "
        "preference between the two hexamers is unknown. No stable "
        "intermediate or assembly order is asserted."
    )
    incoming: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    tenb: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter((1 / 4) / (U * U * U * T), nonnegative=True)
    fold = cycle(rate=exchange * incoming * ox,
                 per_cycle=[move(1, incoming, tenb), move(1, ox, red)])
    dock = cycle(rate=assembly * paired * paired * ten * tenb,
                 per_cycle=[spend(2, paired), spend(1, ten), spend(1, tenb), form(1, complement)],
                 publish_extent=True)


incoming = cell.stock(matrix, "ims_timm10b_last_pair", U)
tenb = cell.stock(matrix, "ims_mature_timm10b", U)
# Closed hexamer awaiting AGK. l03_agk turns it into the l03_timm22 complement.
hexamer = cell.stock(matrix, "ims_tim9_tim10_tim10b_hexamer", U)
parts: tuple[Component, ...] = (
    Timm10bDocking(incoming=incoming, ox=oxidized, red=reduced, tenb=tenb, ten=ten,
                   paired=paired, complement=hexamer).named("l03_timm10b_docking"),
    # Assumed. One tenth of the 0.05 U/T used for unit machinery, for a
    # single subunit per insertase. Absorbs transcription, translation,
    # TOM passage and the first disulfide. No Translation makes TIMM10B.
    synthesis(incoming, 0.005 * U / T, source="Assumed minor subunit supply, replaceable by measured copies."),
    # Free oxidized TIMM10B only. Rests near 0.1 U when no TIMM10 arrives.
    degradation(tenb, 0.05 / T, source="Borrow the 20 T free lifetime used for unassembled IMS machinery."),
    Access(pool=tenb).named("l03_timm10b_free_access"),
)
# Illustrative. At fixed TIMM22, TIMM29 and TIMM10 pulses, vary TIMM10B
# supply and compare new grooves with new soluble slots and SLC25A20
# insertion. Supplied TIMM10B equals incoming plus free plus docked plus
# degraded. Each dock extent removes 2 TIMM9 and 3 TIMM10 from ring supply.
start: dict[Stock, Quantity] = {incoming: 0 * U, tenb: 0 * U, hexamer: 0 * U}
