"""Give mis-sorted WLS a real end and the WLS cycle a source, and let MON2 turn over.

UPF-Q7Z3U7-Q5T9L3 asks, for MON2 (Q7Z3U7, early endosome membrane) and
WLS (Q5T9L3, Golgi apparatus membrane) in protein turnover, which
molecular form is protected or lost, to reuse its degradation, and to
see which existing function depends on its availability.

The transport half of that pair is already in the cell: l11_dop1b has
MON2 recruiting DOP1B at the recycling endosome (Q7Z3U7, PMID 32404555)
and routing endocytosed WLS either into a retrieval carrier or into
`lysosome_destined_wls`, and l11_wls_retromer adds the SNX3-retromer
hold. What is missing is precisely the turnover the question names:

- `lysosome_destined_wls` is a dead end. Nothing degrades it, so WLS
  that fails retrieval accumulates as a bookkeeping stock instead of
  being destroyed. The papers l11_wls_retromer already cites measure the
  opposite: Wls is unstable when retrieval fails (Port et al. 2008,
  PMID 18160348, and Belenkaya et al. 2008, PMID 18193032, both in fly
  and mammalian cells with Vps35/Vps26 loss; direction and the
  degradative fate measured, no rate reported). Degrading it here is the
  protected-or-lost distinction the claim asks for: the ER/Golgi escort
  form is protected by MON2-dependent retrieval, the endosomal form that
  misses it is lost.
- With that sink in place the WLS cycle has no source. `er_wls`
  (l03_porcn `escort`) starts at 0.5 U and is only ever returned, never
  made, so every lysosomal event would drain WNT3A export permanently.
  WLS resupply is a missing process, so this file takes the shared
  effective-supply route of runs.protein_turnover.
- MON2 itself sits at a fixed 1 U in l11_dop1b with no supply or loss,
  which silently makes the pair's gating permanent. One supply and one
  loss make the gate depend on MON2 abundance over time.

Ownership. This file is the single owner of three previously unowned
processes: degradation of `lysosome_destined_wls`, supply of `er_wls`,
and supply and loss of `recycling_endosome_mon2`. l11_dop1b keeps
DOP1B's pair and l03_porcn keeps PORCN's; neither is touched here.
One line is added in l11_dop1b, the owner's own file, so that
`recycling_endosome_mon2` carries a share policy now that both the
DOP1B pairing and this loss draw on it; by the one-policy-per-stock rule
that line belongs in the declaring file and not here. `er_wls` needs no
policy for this change: supply only adds to it and does not draw on it.

What another component sees. `er_wls` is spent by l03_porcn's
WntProcessing when palmitoleoylated WNT3A is captured for export, so
secreted WNT3A depends on escort availability; l11_dop1b's `restore`
returns Golgi WLS to the same pool, and l11_wls_endocytosis and
l11_wls_exosome draw on the surface and endosomal forms. Raising or
lowering MON2 now changes how much WLS survives each round, and the
balance between this supply and this lysosomal loss sets where the
escort pool settles.

Rates. Measured: WLS is 8.14e+03 copies/cell in primary human
hepatocytes (Niu et al. 2022, PMID 35579278, EV2 Tab3 row 6264,
estimated median of 3; whole-cell, with the Golgi/endosome/surface split
and active fraction unknown), which is a low-abundance carrier, so an
escort pool held near its declared 0.5 U rather than a large buffer is
consistent with it. No measurement fixes any coefficient below.
Assumed: 2 T mean residence for WLS already committed to the lysosome,
which absorbs ubiquitination, ESCRT and intralumenal-vesicle sorting and
lumenal proteolysis as one step; amino acids are not tracked, so the
material leaves the model here as it does for every other
runs.protein_turnover loss. Borrowed: the 20 T lifetime convention used
for PORCN in the same pathway (l03_porcn) for MON2, and a WLS supply set
to hold the declared 0.5 U starting pool at that same 0.05/T scale.
Every coefficient is a replaceable placeholder that orders the steps
rather than a prediction.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_porcn import escort as er_wls
from runs.contributions.l11_dop1b import lost as lysosomal_wls, mon as mon2
from runs.protein_turnover import degradation, synthesis

# The lost form. PMID 18160348 and PMID 18193032 measure Wls
# destabilization when endosome-to-Golgi retrieval fails; l11_dop1b's
# `miss` flow delivers that form at 0.25/T but had nowhere to send it.
# 0.5/T is an assumed 2 T residence from delivery to proteolysis.
lysosomal_loss = degradation(
    lysosomal_wls, 0.5 / T,
    source="Lysosomal proteolysis of WLS that missed MON2/DOP1B retrieval. "
           "PMID 18160348 and PMID 18193032: Wls is degraded without retromer "
           "retrieval (measured direction and fate in fly and mammalian cells, "
           "no rate). Assume a 2 T mean residence absorbing ubiquitination, "
           "ESCRT and ILV sorting and lumenal proteolysis as one step. Amino "
           "acids are not tracked. Sole owner of this stock's loss.",
)

# The protected form's source. l11_dop1b returns Golgi WLS to er_wls and
# l03_porcn returns it at each export round, but nothing makes WLS, so
# the cycle had a sink only once the loss above exists.
escort_supply = synthesis(
    er_wls, 0.025 * U / T,
    source="Effective ER supply of new WLS, standing in for WLS transcription, "
           "translation and ER insertion, none of which is modeled. Set to hold "
           "l03_porcn's declared 0.5 U er_wls at the 0.05/T lifetime scale that "
           "file already uses for PORCN. Hepatocyte WLS 8.14e+03 copies/cell "
           "(PMID 35579278 EV2 Tab3 row 6264) is whole-cell and does not fix U. "
           "Assumed rate, sole owner of this stock's supply; l03_porcn owns the "
           "declaration, the starting amount and the export draw.",
)

# MON2 abundance. l11_dop1b holds recycling_endosome_mon2 at a fixed 1 U,
# which makes its gating of DOP1B recruitment permanent. Supply and loss
# at a balanced 1 U keep that reference condition while letting the gate
# respond when either is changed.
mon2_supply = synthesis(
    mon2, 0.05 * U / T,
    source="Effective supply of MON2 at the recycling endosome, balanced to "
           "l11_dop1b's declared 1 U. Q7Z3U7 subcellular location early "
           "endosome membrane (UniProtKB 2026_04). Assumed rate; no MON2 "
           "abundance or half-life is supplied with this claim.",
)
mon2_loss = degradation(
    mon2, 0.05 / T,
    source="Borrow the 20 T functional lifetime l03_porcn assumes for PORCN in "
           "the same secretion pathway. Assumed, not measured. The share policy "
           "this second draw requires is declared with the stock in l11_dop1b.",
)

parts: tuple[Component, ...] = (lysosomal_loss, escort_supply, mon2_supply, mon2_loss)
# No new stock: every form here is declared and started by its owner.
start: dict[Stock, Quantity] = {}
