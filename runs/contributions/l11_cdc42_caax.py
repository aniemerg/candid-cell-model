"""Newly prenylated CDC42 moves to the ER membrane for CAAX processing.

Follow a finite pro-CDC42 pulse through GGTase-I, reversible ER
membrane association, RCE1 cleavage and ICMT methyl esterification to
the CDC42-GDP pool that GEFs load. Compare soluble against ER-held
forms and arriving CDC42-GDP as GGPP, RCE1 or SAM varies. GGPP is
shared with RhoA, YKT6 and Rab clients, RCE1 with RAS and lamin B1,
SAM with RAS, PEMT and histone methylation. Each chain keeps one C20
group and one methyl group and releases one PPi and one tripeptide.
No supply or loss of CDC42 is added. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l01_icmt as icmt, l05_ggtase as gg, l12_lmnb1 as lam
from runs.contributions.l07_ras_caax import RasDelivery
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_fgd5 import gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cdc42Prenylation(gg.Geranylgeranylation):
    source = (
        "R-HSA-9692800 P60953, canonical CVLL isoform. PMID 11149925 "
        "GFP-tagged Cdc42 in living cells sits on ER, Golgi and plasma "
        "membrane with RhoGDI setting the soluble share. Choy et al. "
        "1999 Cell 98:69 the prenylated CAAX motif first targets "
        "proteins to the ER, where processing continues. Borrow the "
        "RhoA law of l05_ggtase, 1/(U² T) transfer on shared GGTase-I "
        "and GGPP, 1/T association with the ER membrane and 0.5/T "
        "return to the soluble form, read as RhoGDI-like extraction "
        "of the unprocessed chain. The brain isoform and its "
        "palmitate are not followed."
    )


class Cdc42Cleavage(lam.LaminCleavage):
    source = "Borrow lamin B1 RCE1 cleavage at 1/(U T) on the ER face, water buffered."


class Cdc42Delivery(RasDelivery):
    source = (
        "PMID 11149925. Assume 1 T mean transit of the methyl ester "
        "from the ER to the membrane CDC42-GDP pool, lumping RhoGDI "
        "pickup and release. GDP on the arriving chain is not debited."
    )


pro, soluble, lipidated, cleaved, ester, fragment = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "pro_cdc42", "soluble_geranylgeranyl_pro_cdc42", "er_geranylgeranyl_pro_cdc42",
        "er_cleaved_geranylgeranyl_cdc42", "er_geranylgeranyl_cdc42_methyl_ester",
        "cdc42_caax_tripeptides",
    )
)
parts: tuple[Component, ...] = (
    Cdc42Prenylation(active=gg.active, ggpp=gg.ggpp, ppi=gg.ppi, client=pro, soluble=soluble,
                     membrane=lipidated).named("l11b_cdc42_geranylgeranylation"),
    # Return to the soluble form and RCE1 cleavage both draw on the ER-associated chain.
    Access(pool=lipidated).named("l11b_er_geranylgeranyl_cdc42_access"),
    Cdc42Cleavage(enzyme=lam.rce1, lipidated=lipidated, cleaved=cleaved,
                  fragment=fragment).named("l11b_cdc42_rce1_cleavage"),
    icmt.TerminalEsterification(enzyme=icmt.active, acceptor=cleaved, ester=ester, donor=icmt.sam,
                                spent=icmt.sah).named("l11b_cdc42_icmt_esterification"),
    Cdc42Delivery(ester=ester, membrane=gdp).named("l11b_cdc42_membrane_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
