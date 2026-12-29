"""Q96ER9 CCDC51 with Q9NUT2 ABCB8: the potassium that entered leaves.

Complex Portal CPX-6083 (human table line 665, ECO:0000353): four
CCDC51 (MITOK) and four ABCB8 (MITOSUR). PMID 31435016 reconstituted
the pair as an ATP-inhibited potassium channel of the inner membrane,
PMID 32653860. The ion is K+, moving from the intermembrane space
into the matrix down the membrane potential. l10_mitok owns assembly,
gating and entry and follows a short pulse before any return.

This file adds the return, so a longer run is a cycle and not a one-way
drain of cytosolic potassium. Electroneutral K+/H+ exchange carries
matrix K+ back out (Garlid and Paucek, Biochim Biophys Acta 2003, the
mitochondrial K+ cycle, mostly rat liver and heart mitochondria). No
carrier is assigned. l03_letm1 keeps LETM1 as a Ca/H exchanger and
infers no potassium flux, and that choice is left alone.

One entry plus one exchange equals one proton returned to the matrix.
l10_mitok already debits one unit of the pooled respiratory drive at
entry, so the exchange debits none. The pooled drive cannot separate
the electrical and chemical parts. The routes that see the change are
cytosolic potassium, shared with the Na/K pump of l10_nak, and ATP
synthase through the drive spent on every turn of the cycle.

Mathieson et al. PMID 29449567 Data 2 row 721: CCDC51 half-lives
211.408 and 189.684 h in non-dividing primary human hepatocytes, gene
level. At the 10 min/T clock used in l03_slc25a13 that is about
1200 T, which supports the conserved subunits of l10_mitok over a
pulse. No supply or loss is added here.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_mitok import potassium
from runs.contributions.l10_nak import potassium_in
from runs.contributions.l10_respiration import gradient


class PotassiumProtonReturn(Component):
    source = (
        "Assumed. Mean matrix residence 10 T at ample drive, half "
        "maximal at 1 U drive so a collapsed gradient stops extrusion. "
        "The coefficient absorbs exchanger abundance, its magnesium and "
        "volume control, and outer membrane passage. Net outward only, "
        "valid while matrix K+ is the smaller term. Buffered protons."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    exchange = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    extrude = flow(source=inside, target=outside,
                   rate=exchange * inside * drive / (half + drive), publish_total=True)


parts: tuple[Component, ...] = (
    PotassiumProtonReturn(inside=potassium, outside=potassium_in, drive=gradient).named("l03_mitok_k_h_return"),
)
# Illustrative. Hold cytosolic ATP low to open the channel and compare
# matrix K+, cytosolic K+ left for the Na/K pump, and drive left for ATP
# synthase with the return on and off. Matrix plus cytosolic K+ is
# conserved across entry and return.
start: dict[Stock, Quantity] = {}
