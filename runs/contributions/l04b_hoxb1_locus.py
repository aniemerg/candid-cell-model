"""R-HSA-5617454. Supply the missing producer of hoxb1_message.

The HOXB1 branch in l04_hoxb1 builds HOXA1:PBX1 and HOXB1:PBX1 pairs and
lets either occupy the HOXB1 r4 enhancer, but nothing transcribes the gene:
hoxb1_message carries a decay and a Translation and has no source, so the
occupied enhancer is a dead end. Close that loop here. Occupied r4 elements
license a small Pol II completion share, and the output feeds the existing
translation, so available_hoxb1, the HOXB1:PBX1 pair, occupancy of HOXB1's
own enhancer and HOXB2 output (l04_hoxb2 reads available_hoxb1 through
Hoxb2Binding) all respond to transcription instead of to an injected
message. Material use is accounted on both sides: each completion debits
the shared implicit_nucleotides external and publishes its total, and the
occupied enhancer and productive Pol II are read, not consumed, so the
template is retained (Pol II itself is recycled by runs.accessibility).

Evidence.
- PMID 7600572 (Poepperl et al., Cell 1995; mouse transgenic reporters plus
  Drosophila assays) shows the conserved Hoxb-1 r4 enhancer drives
  segmental expression only with both an intact HOX and an exd/pbx site.
  That measured requirement is the autoregulatory term: HOXB1:PBX1-occupied
  elements, not free HOXB1, drive output.
- PMID 7831296 (Ogura and Evans, PNAS 1995) and PMID 1975088 (Simeone et
  al., Nature 1990; human NT2/D1 embryonal carcinoma cells, retinoic acid
  time course) place HOXB1 activation downstream of retinoic acid with
  HOXA1-class input initiating before HOXB1 sustains its own expression.
  Both occupied forms therefore feed the same locus.
- PMID 17713478 (Agger et al., Nature 2007; human cells and zebrafish)
  measured KDM6A/UTX as an H3K27 demethylase that clears the repressive
  mark at HOX loci on activation. That is the chromatin gate below: the
  rate reads the shared h3k27_unmarked and h3k27_methylated pools that
  runs.methylation (KDM6A) and PRC2 move, so stopping KDM6A supply or
  raising PRC2 activity lowers HOXB1 output without touching this file.
  The listed regulators ASH2L and DPY30 are already modelled as WRAD
  assembly in l07_ash2l and l07_rbbp5 and are left to those owners; EGR2
  and HOXB3 act on HOXA2 and other targets (l04b_hoxa2_egr2, l04_hoxb3),
  not on the r4 element read here.

Measured, borrowed, assumed. The enhancer composition and the H3K27
dependence are measured, in mouse and human embryonal systems rather than
in one human cell line. The 0.01 U reporter-scale locus weight, the
actb/aldh2 competition denominator and the elongation turnover are borrowed
from l04_mnt and runs.transcription, which already fix the convention that
one completion yields one message equivalent. Equal weight for the
HOXA1-initiated and the autoregulatory occupied forms is assumed; no
relative strength is measured here. Processing and export are folded into
template arrival, as in l04_mnt, so the message appears directly in the
cytosolic pool that l04_hoxb1 owns. The gate is the unmethylated fraction
of the global H3K27 pool, a stand-in for a locus-resolved mark and not a
measured dose response; the +1 U in each denominator keeps the rate finite
when a pool is empty and absorbs the untracked loci.

Illustrative, not a prediction, and untested. As elsewhere in this HOX
branch the cohort is conditional: with hoxb1_enhancer_sites at 0 U nothing
is transcribed, and a scenario that supplies r4 elements with HOXA1:PBX1
input switches the loop on. Compare matched HOXA1 input with KDM6A supply
present and stopped for hoxb1_message, available_hoxb1 and HOXB2 output.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, function, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_hoxb1 as b1, transcription as tx
from runs.nuclear_inventory import marked, unmarked


@function(units_of="productive")
def licensed(productive: Quantity, unmarked: Quantity, methylated: Quantity) -> Quantity:
    """Share of productive Pol II a locus may use at the current H3K27 state.

    Reads the mark without consuming it, as the locus gates in
    runs.transcription do. PMID 17713478 reports clearance of H3K27me3 on
    HOX activation; the linear fraction is an assumed form.
    """
    return productive * unmarked / (unmarked + methylated + 1 * U)


class Hoxb1LocusOutput(Component):
    source = (
        "PMID 7600572 r4 enhancer requirement with the l04_mnt reporter-scale "
        "completion weight and the PMID 17713478 H3K27 gate. Occupied elements "
        "and Pol II are retained; nucleotides are debited as an external."
    )
    productive: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    methylated: Stock = reads_amount(U)
    initiated: Stock = reads_amount(U)
    sustained: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=(
            ac.elongation.turnover
            * licensed.of(productive, unmarked, methylated)
            * (initiated + sustained)
            / (actb + aldh2 + 1 * U)
        ),
        publish_total=True,
    )


# No new stock: every pool here is declared and started by its own owner
# (l04_hoxb1 for the enhancer forms and the message, runs.nuclear_inventory
# for H3K27, runs.accessibility for Pol II, runs.transcription for the
# competing loci).
output = Hoxb1LocusOutput(
    productive=ac.productive, unmarked=unmarked, methylated=marked,
    initiated=b1.occupied_a, sustained=b1.occupied_b,
    actb=tx.actb_available, aldh2=tx.aldh2_available, message=b1.message,
).named("l04b_hoxb1_transcription")
parts: tuple[Component, ...] = (output,)
start: dict[Stock, Quantity] = {}
