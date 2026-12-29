"""TAZ takes TBX5 and then brings in PCAF, spending three shared pools.

R-HSA-2032794: WWTR1 (TAZ), TBX5 and PCAF form a complex. Its
reference is PMID 16332960.

Measured. Murakami 2005 (PMID 16332960, PNAS) identified TAZ as a
potent TBX5 coactivator: TAZ directly associates with TBX5 and
markedly stimulates TBX5-dependent promoters by interacting with the
histone acetyltransferases p300 and PCAF; YAP, which shares TAZ's
functional domains, also stimulates TBX5-dependent transcription,
possibly as a heterodimer with TAZ; TBX5 lacks the PY motif that
mediates other TAZ partnerships and contacts TAZ through several
domains including its carboxyl terminus; and Holt-Oram truncation
mutants of TBX5 were markedly impaired in associating with and being
stimulated by TAZ.

So the order is given: TAZ binds TBX5 first, and the pair then
recruits the acetyltransferase. Both steps are built in that order, one
TAZ per TBX5 and one PCAF per pair, which is the only stoichiometry
the source supports.

Scope. The Holt-Oram truncation mutants are disease alleles with no
stock and are not built. p300, named alongside PCAF, is left out of
this complex on purpose: the event names PCAF, and free p300 is
already the most contested pool in this cell, drawn by the AUTS2
complex, the CITED2 pair and its four promoters, the glycerol kinase
exchange, the MITF-M K206 writer and the CEBPE enhancement, and now
moved into a repressed CRD1 form by SIRT1 in l07_sirt1_p300. Adding a
sixth claim on it without the event asking would change those balances
for no stated gain. The YAP arm has no stock either. All three are
unknown here, not zero.

What limits this step. Every one of the three partners is a
conditional pulse in its owner and starts absent or near it, so in the
generic baseline nothing assembles at all and the question has no
single answer; under a pulse, whichever is supplied least limits.
Free nuclear TAZ of l07_wwtr1 is also taken by SMAD2:SMAD4, and that
competition is real: the same molecule either coactivates TBX5 here or
joins the SMAD reporter complex there, and each complex formed denies
the other. Available TBX5 of l07_nkx_tbx5 is also taken by the NPPA
promoter, both on its own and in the joint state with NKX2-5.
Assembled KAT2B-SAGA of l07_pcaf is the writer for H3K9 acetylation
from the shared SAGA acetyl-CoA donor, so a PCAF held here is one not
acetylating H3K9, and the GCN5-SAGA route of l07_saga gains the donor
it leaves.

How that affects the next use of the product. The complex this step
makes is a coactivator, and its intended next use, stimulating a
TBX5-dependent promoter, is the part this change does not build. The
one TBX5-responsive promoter in this cell is NPPA, whose vacant site
and output component belong to l12_hand2 and whose productive state in
l07_nkx_tbx5 is the joint NKX2-5 and TBX5 footprint; adding a
TAZ-stimulated arm there means a second output owner on someone else's
template, which belongs with that author. So the effect carried here
is the one the three shared pools make visible: assembling the complex
lowers NPPA occupancy by withdrawing TBX5, lowers SMAD-reporter
engagement by withdrawing TAZ, and lowers H3K9 acetylation by
withdrawing PCAF, while the complex itself accumulates and waits.
Reading that as the whole of Murakami's result would invert it, and it
is flagged here rather than papered over.

Rates, borrowed. Both contacts use the 1/(U T) capture and 2 T
residence of the TAZ contact in l07_wwtr1, which is itself the
SMAD2-transport scale; no affinity or dissociation rate is reported
for either partnership. Each partner returns intact on release, and
none of the three turns over here: TAZ keeps its supply route in
l07_wwtr1, TBX5 its pulse in l07_nkx_tbx5, PCAF its supply and 20 T
loss in l07_pcaf, and the sharing policies that free TAZ and assembled
KAT2B-SAGA now need were added in those owners' files.

Compare a TAZ pulse with none at matched TBX5 and PCAF, and then PCAF
present and absent at fixed TAZ and TBX5, and follow the pair and the
ternary, NPPA occupancy and message, the SMAD reporter, and H3K9
acetylation with its donor. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_nkx_tbx5 as cardiac, l07_pcaf as hat, l07_wwtr1 as w
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class TazTbxPair(w.TazContact):
    source = (
        "PMID 16332960: TAZ directly associates with TBX5, through "
        "several domains and without a PY motif. One TAZ per TBX5. Keep "
        "the 1/(U T) capture and 2 T residence of the TAZ contact in "
        "l07_wwtr1. No affinity was reported."
    )


class PcafRecruitment(w.TazContact):
    source = (
        "PMID 16332960: TAZ stimulates TBX5-dependent promoters by "
        "interacting with PCAF. One assembled KAT2B-SAGA per TAZ:TBX5 "
        "pair, recruited after the pair forms, at the same borrowed "
        "1/(U T) capture and 2 T residence. Released intact."
    )


pair, ternary = (cell.stock(nucleus, key, U) for key in ("wwtr1_tbx5", "wwtr1_tbx5_kat2b"))
# Free nuclear TAZ and assembled KAT2B-SAGA each gained a second draw
# here, so their one policy each was added in their owners, l07_wwtr1
# and l07_pcaf. Available TBX5 keeps its policy in l07_nkx_tbx5. The
# pair is drawn by its own release and by PCAF recruitment, so its
# policy sits here; the ternary is drawn only by its own release.
parts: tuple[Component, ...] = (
    TazTbxPair(reader=w.taz, free=cardiac.tbx, bound=pair).named("l07_wwtr1_tbx5_pair"),
    Access(pool=pair).named("l07_wwtr1_tbx5_access"),
    PcafRecruitment(reader=hat.pcaf, free=pair, bound=ternary).named("l07_wwtr1_tbx5_kat2b"),
)
# Neither complex exists at the start.
start: dict[Stock, Quantity] = {pair: 0 * U, ternary: 0 * U}
