"""R-HSA-2025723. Can a second sulfated repeat feed B3GNT7?

Choose B4GALT4 on one accessible N-linked antenna, a subset of
keratan precursors. NBK593988 supports terminal GlcNAc sulfation
before galactosylation. Start with an additional terminal GlcNAc
already linked beta1,3 to one monosulfated LacNAc unit. Keep the
internal galactose unsulfated. This yields L2L2 as defined in
PMID 14706853. Use the corneal processing context of l02_b3gnt7,
without assigning keratan class from the protein core alone.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_b3gnt7 import KeratanSulfation, chst6, paps, pap, b4galt4, l2l2, gal, udp
from runs.contributions.l02_chst4 import SulfatedBranchExtension
from runs.contributions.l03_dystroglycan import golgi_stock


antenna = golgi_stock("keratan_n_glcnac_l2")
sulfated = golgi_stock("keratan_n_glcnac6s_l2")
parts: tuple[Component, ...] = (
    KeratanSulfation(active=chst6, donor=paps, spent=pap, acceptor=antenna,
                     product=sulfated).named("keratan_second_sulfate"),
    SulfatedBranchExtension(active=b4galt4, donor=gal, released=udp, acceptor=sulfated,
                            product=l2l2).named("keratan_second_gal"),
)
# Compare third-repeat delivery and L2L4 use at matched UDP-Gal
# across antenna pulses. One PAP and one UDP per new L2L2 end.
# Count sites across both new states and all downstream extensions.
start: dict[Stock, Quantity] = {antenna: 0 * U, sulfated: 0 * U}
