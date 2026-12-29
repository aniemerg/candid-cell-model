"""Supply the CLTB light chain so the B-variant triskelion can form.

CPX-26710 (Complex Portal, human, ECO:0005544) is the endocytosis-mediating
clathrin complex with three CLTB (P09497) and three CLTC (Q00610). Its
references PMID 34970544, 36759616, 30975920 and 32907943 come from the
packet and are read as data.

Which component is limiting. CLTB, and not by a rate: the assembly itself
is already coded. l11_cltc loads three CLTB onto the heavy trimer and
delivers the finished unit to the exchangeable coat, and the pool it loads
from, available_cltb, is declared there with its allocation policy and a
0 U start, but nothing ever produced it. The A arm has a translation in
l11_clta; the B arm had none, so CPX-26710 could not form at all. This
module gives CLTB the same supply its paralogue has: an optional message
pulse, the shared ribosome pool and the common decay, so the limiting
component becomes a quantity a run can vary rather than a structural zero.

What competing assembly draws from the same stock. The heavy trimer,
available_cltc_trimer, is declared in l11_clta and carries the single
cltc_hub_choice policy. Loading three CLTA there sends the triskelion to
the l01_bridge mitotic scaffold and the TACC3 route; loading three CLTB
sends it to the endocytic coat. Those two now genuinely compete for each
hub, which is the comparison l11_cltc describes and could not run. CLTB
translation also draws on the shared free ribosome pool, so it competes
with CLTA, CLTC and every other message in the cell.

What the completed assembly does. The B triskelion becomes a unit of the
exchangeable clathrin lattice of l08_ap1b. That lattice is what AP-1B
carriers use, what the AP-2 pits return on scission in l11_kiaa0319,
l11_ubqln2 and the cargo routes built on them, including the FZD4 and
FZD5-ROR2 routes in l11_fzd4_arrb2 and l11_fzd5_ror2, and what l01_cltb
mobilizes with CKAP5 and TACC3 for the spindle. So the supply added here
reaches coated-pit traffic and the mitotic redistribution through one pool.

Counts. Each message, ribosome and light chain is one unit; three CLTB go
into each complete B triskelion, as l11_cltc counts them, and the free
light chains counted here are the same pool it loads. No new clathrin
state is declared, so nothing is double counted.

Values. Measured and not mapped: hepatocyte half-lives of 47.637 and
40.54 h for CLTB and 71.504 and 72.123 h for CLTC in two replicates
(PMID 29449567 Data 2 rows 915 and 916). These are whole-cell gene-level
values with no mapping to T, and they are mostly assembled protein, so they
are not used as a lifetime. Their ratio is the one transferable thing in
them: the light chain turns over faster than the heavy chain, by about
1.6-fold. Borrowed: the orphan-chain scale of l11_cltc, 0.1/T for an
unassembled heavy chain, itself borrowed from free adaptin; the message
decay, ribosome loading and completion rates of runs.contributions.
translation, as l11_clta uses them. Assumed: the free CLTB loss here is
that orphan scale times the measured ratio, 0.16/T, which transfers a
whole-protein ratio to the orphan form and is the replaceable part; the
message rests at 0 U as an optional pulse, exactly as clta_mrna does, so
the default cell is unchanged and an A against B comparison supplies both
messages; no isoform bias in loading or in coat function is introduced,
which l11_cltc states it has no measurement for.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l11_cltc import light
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation

message, inactive, engaged = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cltb_mrna", "inactive_cltb_mrna", "cltb_ribosomes",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("cltb_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=light).named("translate_cltb"),
    # The only loss on free CLTB, owned here with its supply. The stock,
    # its start and its loading policy stay in l11_cltc.
    degradation(light, 0.16 / T,
                source="l11_cltc orphan heavy-chain 0.1/T scaled by the measured "
                       "CLTB to CLTC half-life ratio, 72 h over 44 h (PMID 29449567 "
                       "Data 2 rows 915 and 916). Whole-protein ratio, orphan form."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
