"""ESR1 and PELP1 supply a BCAS3-associated fraction of nuclear PCAF.

Q9H6U6, PMID 17505058. Borrow estrogen-responsive human cell chromatin
and expression results only for a permissive epithelial pulse. Assume
free PELP1 rapidly exchanges with nucleoplasm while WDR18-bound PELP1
cannot. Require one PELP1 per promoter-bound ESR1 dimer. Rapid export
and nuclear arrival. BCAS3-associated HAT activity and PCAF association
motivate retaining PCAF activity during binding. Neither intrinsic BCAS3
catalysis nor an increase in activity nor intact SAGA recruitment was
demonstrated. Use the existing PCAF cohort as the exchangeable source.

With ESR1, PCAF and PELP1 present compare WDR18 assembly inputs. Follow
TFF1 competition, BCAS3 translation, bound PCAF K9 output and residual
PCAF for HMGN3. Preserve free plus two occupied promoter states, count
one PELP1 in the productive state and one PCAF per BCAS3 contact. A
single K9 transfer debits one shared acetyl donor and returns CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_pcaf as p, transcription as tx, translation as tr
from runs.contributions.l04_esr1 import esr1, TFF1Induction
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_wdr18 import pelp1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class BcasSite(PromoterBinding):
    source = "PMID 17505058. Borrow 1/(U T) accessible capture and 2 T residence."


class BcasContact(NucleosomeContact):
    source = "Assume unit encounters at 1 U with 2 T residence for both associations."


site, bound, active, chain, held = nuclear = tuple(
    cell.stock(nucleus, "bcas3_" + k, U) for k in ("site", "esr1", "esr1_pelp1", "free", "pcaf")
)
message, inactive, busy = cyt = tuple(
    cell.stock(cytosol, "bcas3_" + k, U) for k in ("mrna", "inactive", "ribosomes")
)
# Optional promoter cohort, use 0.001 U as at TFF1 in the responsive state.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
parts: tuple[Component, ...] = (
    BcasSite(free=esr1, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    BcasContact(reader=pelp1, free=bound, bound=active).named("bcas3_pelp1"),
    TFF1Induction(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=active, message=message).named("bcas3_induction"),
    tr.MessageDecay(message=message, inactive=inactive).named("bcas3_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_bcas3"),
    degradation(chain, 0.05 / T, source="Borrow free PCAF 20 T lifetime and protect complexes."),
    BcasContact(reader=chain, free=p.pcaf, bound=held).named("bcas3_pcaf_capture"),
    p.PcafAcetylation(enzyme=held, dimethyl=p.me2, donor=p.s.acetyl_coa,
                     acceptor=p.s.k9_free, marked=p.s.k9_ac, coa=p.s.coa).named("bcas3_pcaf_write"),
    *(RemodelerAccess(pool=s).named(f"bcas3_access_{i}") for i, s in enumerate((bound, pelp1, chain, p.pcaf))),
)
