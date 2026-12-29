"""UPM-O14773. TPP1 needs its Asn286 glycan to fold, sort and self-activate.

PMID 14702339 (human TPP1 mutants in CHO and HEK293 cells, abstract
read): all five N-glycan sites are used. Loss of Asn286 misfolds the
proenzyme. Most of it is secreted with residual activity after acid,
and a small part reaches lysosomes in an unstable form. Asn210 and
Asn286 glycans are the preferred phosphomannose acceptors. PMIDs
11054422 and 19038966 (abstracts) and PMC2635056 (PMID 19038967):
purified human pro-TPP1 is inactive and cuts itself at acid pH, faster
as pH falls, and needs at least partial glycosylation to do so.

l09_tpp1 received finished enzyme from synthesis. The lysosomal
proenzyme now receives that supply and the acid pool of l08_zinc
converts it, so acid sets both TPP1 formation and TPP1 cleavage of
the TAPL peptide, with the leucine tripeptide passed to CTSH and
PLBD1. An optional ER pulse runs through the shared OST-A, LLO and
COPII pools first. Vary LLO at fixed chain input and compare mature
TPP1 with the secreted form. Count TPP1 over all pools here plus
mature_tpp1. Only the Asn286 donor is counted. The other four glycans
are taken as present.

Hepatocyte half-life 93.7 and 100.4 h (PMID 29449567) stays unmapped
to T. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_cdh1_ost import CadherinWindow
from runs.contributions.l02_ost import carrier, donor
from runs.contributions.l06_osta import active
from runs.contributions.l08_zinc import acid, lysosome
from runs.contributions.l09_tpp1 import enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Asn286Window(CadherinWindow):
    source = (
        "Assume STT3A acts on this site during translocation at the CDH1 "
        "rates, 1/(U T) capture and transfer against 1/T loss of access. "
        "PMID 14702339 supports the site and the fate, not the OST form."
    )


class ProTpp1Routes(Component):
    source = (
        "PMID 14702339 for direction. Assume 2 T Golgi phosphomannose "
        "tagging and lysosomal delivery, as for IDUA, and the same 2 T for "
        "secretion of the misfolded form. The small lysosomal part of that "
        "form and the ER-held part seen in CHO cells are left out."
    )
    golgi: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    misfolded: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    sort = flow(source=golgi, target=arrived, rate=delivery * golgi, publish_total=True)
    leak = flow(source=misfolded, target=secreted, rate=delivery * misfolded, publish_total=True)


class AcidActivation(Component):
    source = (
        "PMC2635056 shows faster maturation at lower pH in vitro. Assume "
        "first order in proenzyme, a 1/T ceiling and the 1 U acid midpoint "
        "used for cleavage in l09_tpp1. The 2 U starting acid gives 0.67/T. "
        "The released propeptide and water are not tracked."
    )
    proenzyme: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    activate = flow(source=proenzyme, target=mature,
                    rate=ceiling * proenzyme * acid / (1 * U + acid), publish_total=True)


chain, engaged, folded, loaded, outbound, golgi, misfolded, secreted = pulse = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_tpp1_asn286_exposed", "er_tpp1_ost_a", "er_glycosylated_pro_tpp1",
        "coated_pro_tpp1", "outbound_pro_tpp1", "golgi_pro_tpp1",
        "er_misfolded_pro_tpp1", "secreted_misfolded_pro_tpp1",
    )
)
proenzyme = cell.stock(lysosome, "lysosomal_pro_tpp1", U)
parts: tuple[Component, ...] = (
    Asn286Window(chain=chain, enzyme=active, occupied=engaged, donor=donor, carrier=carrier,
                 modified=folded, missed=misfolded).named("l09_tpp1_asn286_glycosylation"),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("l09_pro_tpp1_export"),
    ProTpp1Routes(golgi=golgi, arrived=proenzyme, misfolded=misfolded, secreted=secreted),
    AcidActivation(proenzyme=proenzyme, mature=enzyme, acid=acid),
    Access(pool=proenzyme).named("l09_pro_tpp1_access"),
    synthesis(proenzyme, 0.115 * U / T, source=(
        "Moved here from mature TPP1 in l09_tpp1. Glycosylated proenzyme "
        "arriving outside the ER pulse. 0.1 U/T matures and 0.015 is lost.")),
    degradation(proenzyme, 0.1 / T, source="Assume the 10 T loss of mature TPP1."),
)
# 0.15 U matures at 0.1 U/T with 2 U acid, which holds mature TPP1 at 1 U.
start: dict[Stock, Quantity] = {**{s: 0 * U for s in pulse}, proenzyme: 0.15 * U}
