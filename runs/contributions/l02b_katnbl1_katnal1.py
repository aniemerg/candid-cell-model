"""Q9H079 KATNBL1 with Q9BW62 KATNAL1, the second catalytic chain.

The limiting part is one con80-like interface on KATNBL1, shared by two
catalytic chains. PMID 26929214 (Cheung, Senese, Kuang, Bui,
Ongpipattanakul, Gholkar, Cohn, Capri, Whitelegge, Torres, Mol Cell
Proteomics 2016;15:1658-69; mammalian Katanin interaction network from
affinity proteomics plus in vitro severing) reports that KATNBL1
associates with KATNA1 *and* KATNAL1, that it reaches spindle poles only
during mitosis because an N-terminal NLS sequesters it in the nucleus in
interphase, that it regulates Katanin A subunit severing in vitro, and
that KATNB1 competes the KATNBL1 interaction with both A subunits. The
UniProt function lead for this entry names KATNAL1 specifically:
"Regulates microtubule-severing activity of KATNAL1 in a
concentration-dependent manner in vitro."

What is already here and what this adds. l01_katnbl1 took the same record
and built only the KATNA1 arm, declaring mitotic_free_katnbl1 and the
katna1_katnbl1 complex, and its note says in as many words that "KATNAL1
binding and any severing by the held pair are not resolved". This module
resolves the binding half for KATNAL1, the chain the function lead
actually names, reusing that pool and that contact class rather than
declaring anything parallel. No new regulator pool, no new rate form and
no new turnover: mitotic_free_katnbl1 keeps its single declaration,
starting amount, Access policy, nuclear-release synthesis and degradation
in l01_katnbl1, and available_katnal1_rings keeps its declaration,
starting amount, enzyme_access share and turnover in l01_katnal1.

What changes over time and what another component sees. One KATNBL1 holds
one free KATNAL1 ring. A held ring cannot dock a lattice position in
KataninLikeCapture, so with KATNBL1 present the KATNAL1 route makes fewer
occupied sites, fewer gaps in l01_katanin and less extracted tubulin into
the l06_ift74 soluble pool, and spends less ATP; released rings return to
the same available_katnal1_rings pool that KATNA1-independent degradation
and docking draw on. Because this uses the same mitotic_free_katnbl1 pool
as the KATNA1 hold, the two catalytic chains now compete for one
regulator: adding KATNAL1 withdraws KATNBL1 from KATNA1 and raises free
p60 for the KATNB1 pairing of l12_katnb1, and adding KATNA1 does the
reverse. That competition is the systems-level reading of the record's
own competition experiment, in which KATNB1 displaces KATNBL1 from both
chains, so at equal supply p80 wins and KATNBL1 acts only on the chains
p80 leaves over.

Context. The route is off in interphase and at zero supply, because
mitotic_free_katnbl1 is filled only by the envelope-breakdown release
synthesis that l01_katnbl1 owns and starts at 0 U/T. That is the NLS
sequestration of PMID 26929214 carried over unchanged, not a new gate.

Measured, borrowed, assumed.
  Measured: the KATNBL1:KATNAL1 association, the mitosis-restricted
    spindle-pole localisation, the interphase nuclear sequestration, the
    regulation of A subunit severing in vitro and the KATNB1 competition
    for both chains (PMID 26929214, human and mammalian proteins).
  Borrowed: the 1/(U T) encounter and 2/T escape that l01_katnbl1 set for
    the KATNA1 hold, carried here unchanged.
  Assumed: that KATNBL1 has no preference between KATNA1 and KATNAL1, so
    both holds use one rate pair. None is reported, and the competition
    assay treats the two chains alike. Replace when a measured ratio for
    either chain is available.

What the hold absorbs. Neither the UniProt lead nor PMID 26929214 gives
the *direction* of the concentration-dependent modulation, so the complex
is modelled as not docking the lattice while it lasts, matching the
reading l01_katnbl1 already applied to KATNA1. Whether the
KATNBL1:KATNAL1 pair severs faster, slower or not at all than a free
KATNAL1 ring is unknown here, not zero; a measured direction would be
coded as a changed extraction rate on a held-pair route rather than as
this all-or-nothing hold. KATNAL2, the third A-like chain in the same
record, is not in this cell and is not added. Hepatocyte copy numbers and
half-lives are whole-cell interphase values and set no amount here, as
l01_katnbl1 and l01_katnal1 both already state for their own pools.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_katnal1 import active
from runs.contributions.l01_katnbl1 import AlternativeRegulator, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LikeChainRegulator(AlternativeRegulator):
    source = (
        "PMID 26929214. Measured: KATNBL1 associates with KATNAL1 as well "
        "as KATNA1, and KATNB1 competes both interactions. Assumed: the "
        "same 1/(U T) encounter and 2/T escape l01_katnbl1 set for the "
        "KATNA1 hold, with no preference between the two A-like chains "
        "because none is reported. Only free rings are bound, so a ring "
        "already docked on the lattice aborts or extracts at its own rate "
        "in l01_katnal1 first."
    )


held = cell.stock(cytosol, "katnal1_katnbl1", U)
parts: tuple[Component, ...] = (
    LikeChainRegulator(regulator=mobile, chain=active,
                       held=held).named("l02b_katnbl1_katnal1_hold"),
)
# The held state counts one KATNAL1 ring and one KATNBL1. No Access policy
# and no synthesis or degradation are added: mitotic_free_katnbl1 and
# available_katnal1_rings each keep the one policy and the one turnover
# pair their own owner declares, and this is only a second demand on them.
# At fixed KATNA1, KATNAL1 and KATNB1, vary mitotic_free_katnbl1 and
# compare katna1_katnbl1 against katnal1_katnbl1, the free rings left to
# each route, gaps in l01_katanin and soluble tubulin in l06_ift74.
start: dict[Stock, Quantity] = {held: 0 * U}
