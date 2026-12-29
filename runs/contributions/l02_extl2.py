"""Q9UBQ6 EXTL2. An alpha-GlcNAc cap that ends a linker.

PMID 10318803 (recombinant human enzyme, GO:0006044 IDA): EXTL2 is an
alpha1,4-N-acetylhexosaminyltransferase that transfers GlcNAc or
GalNAc from the UDP sugar to the glycosaminoglycan linkage region.
PMID 23395820 and the summary in PMID 24176719: EXTL2 acts on the
tetrasaccharide while its xylose still carries the FAM20B phosphate,
the capped product is not extended, and EXTL2-knockout mice make
more glycosaminoglycan. No rate constant is mapped to U.

Physical step: on a FAM20B-marked linker, after GlcAT-I has added
GlcA, EXTL2 can add one alpha-GlcNAc before PXYLP1 removes the
phosphate. The capped, still phosphorylated pentasaccharide is a
dead end. Each cap spends one UDP-GlcA and one luminal UDP-GlcNAc
and releases two UDP. The second mechanism is linker supply. Caps
compete with the PXYLP1 route of l02_pxylp1, so fewer plain
tetrasaccharides reach EXTL3 priming and CSGALNACT1, and both
heparan and chondroitin initiation fall as EXTL2 rises.

The phosphorylated tetrasaccharide is transient in this cell, so the
GlcA addition and the cap are one coupled step, as for PXYLP1. The
GalNAc transfer of PMID 10318803 is not coded. Count linkers across
plain, phosphorylated, completed and capped forms. The phosphate
stays on the capped product.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_has1 import uronate
from runs.contributions.l02_pxylp1 import phosphorylated
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_b3gat3 import enzyme as glcat1
from runs.protein_turnover import degradation, synthesis


class LinkerTermination(Component):
    source = (
        "Assumed. Same random-encounter form as the coupled PXYLP1 "
        "completion, at one quarter of its 1/(U3 T) so that capping "
        "is the minority fate at equal enzymes. The knockout result "
        "gives a direction, not this ratio. Borrow the 0.1 U "
        "UDP-GlcNAc half-point used for MGAT1. Enzymes are read and "
        "retained. Protons and metals buffered."
    )
    extl2: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    glca: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    coupling = parameter(0.25 / (U * U * U * T), nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    cap = cycle(
        rate=coupling * extl2 * transferase * phosphorylated * glca * glcnac / (half + glcnac),
        per_cycle=[move(1, phosphorylated, capped), move(1, glca, udp), move(1, glcnac, udp)],
        publish_extent=True,
    )


active = golgi_stock("active_extl2")
capped = golgi_stock("glcnac_capped_phospho_linker")
parts: tuple[Component, ...] = (
    LinkerTermination(extl2=active, transferase=glcat1, phosphorylated=phosphorylated,
                      capped=capped, glca=uronate, glcnac=lumen, udp=udp).named("l02_extl2_linker_cap"),
    synthesis(active, 0.05 * U / T, source="Assume steady Golgi delivery balancing loss at 1 U."),
    degradation(active, 0.05 / T, source="Borrow the 20 T lifetime used for FAM20B and EXTL3."),
)
# Vary EXTL2 at fixed FAM20B and PXYLP1 and compare capped linkers
# with heparan and chondroitin initiation. Set coupling to zero to
# recover the earlier comparisons.
start: dict[Stock, Quantity] = {active: 1 * U, capped: 0 * U}
