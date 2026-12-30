"""Partition phosphorylated PRMT5-WDR77 assemblies between H3 and H4.

R-HSA-3215426, PMID 18404153. COPR5/COPRS recruits PRMT5 and
favors H4R3 over H3R8 in histone assays. Approximate preference by
exclusive routing, one adaptor per competent unit. No further kinase
activation or ATP charge on exchange. Bound units retain the kinase
and must release COPRS before dissociating via l07_h3r8.

Count two successive transfers (R-HSA-5205861 for the first) with
finite SAM, retaining symmetric product separately. Increasing COPRS
removes active complexes from H3 writing while making the supplied
H4R3 cohort available to methylation. Other H4 positions are unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_h3r8 import active
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CoprsBinding(BAF45Binding):
    source = "Q9NQ92. Assume WDR77 exchange scale 1/(U T) and 2 T mean residence."


class R3Writing(SmTransfer):
    source = "PMID 18404153. Match H3R8 illustrative 0.25/(U² T) for each methyl group."


adaptor = cell.stock(nucleus, "free_coprs", U)
h4_writer = cell.stock(nucleus, "coprs_ccnd1_cdk4_prmt5_pt5_wdr77", U)
bare, mono, symmetric = (cell.stock(nucleus, "h4r3_" + x, U) for x in ("free", "me1", "me2s"))
parts: tuple[Component, ...] = (
    CoprsBinding(scaffold=active, partner=adaptor, assembled=h4_writer),
    RemodelerAccess(pool=active).named("pt5_prmt5_access"),
    RemodelerAccess(pool=adaptor).named("coprs_access"),
    synthesis(adaptor, 0 * U / T, source="Optional nuclear COPRS pulse."),
    degradation(adaptor, 0.1 / T, source="Borrow 10 T WDR77 module lifetime while free."),
    *(R3Writing(enzyme=h4_writer, donor=sam, spent=sah, substrate=x, product=y).named(name)
      for x, y, name in ((bare, mono, "r3_first"), (mono, symmetric, "r3_second"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, h4_writer, bare, mono, symmetric)}


# COPRS (UniProt Q9NQ92, GO:0042393) supplies the nucleus pool read by CoprsBinding.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "COPRS", adaptor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
