"""A BAP18-containing fraction of NURF can occupy H3K4me3.

Q8IXM2 PMID 20850016 supports BAP18 association. PMID 14609955
reports human BPTF, SNF2L and RbAp proteins with nucleosome-dependent
ATPase activity. Select one RBBP4 per SMARCA1:BPTF unit and one
BAP18. Model this fraction only. Neither BAP18 dependence of all
NURF nor stimulation of ATP turnover by BAP18 is established.
PMC4690523 supports BPTF K4me3 recognition. No conversion of isolated
PHD peptide affinity into U. Omit weaker contacts and multivalency.

At fixed BPTF, SMARCA1 and RBBP4 compare BAP18 pulses. Follow
TAF3 and JADE1 access to methylated tails and RBBP4 left for NuRD.
Count one of each subunit in assembled and localized NURF, plus one
protected tail while docked. Count single ATP hydrolysis events with
ADP and Pi return, without assigning net nucleosome displacement or a
direction of transcriptional response. All assemblies are reversible.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nurd_core import rbbp4
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class NurfContact(NucleosomeContact):
    source = "Assume ordered effective 1/(U T) capture and 2 T residence as for HMGN."


class NurfHydrolysis(Component):
    source = "PMID 14609955. Assume 1/(U T) ATP use per docked complex with rapid ATP exchange."
    docked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=k * docked * atp, per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


bap18, bptf, motor, pair, trimer, assembled, bound = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_bacc1", "free_bptf", "free_smarca1", "bptf_bap18", "bptf_bap18_rbbp4",
    "nurf_smarca1_bap18", "nurf_smarca1_bap18_k4me3",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    *(rule for s in (bap18, bptf, motor) for rule in (
        pt.synthesis(s, 0 * U / T, source="Optional nuclear subunit supply."),
        pt.degradation(s, 0.05 / T, source="Match free CHD4 20 T lifetime."),
    )),
    *(NurfContact(reader=x, free=y, bound=z).named(f"nurf_contact_{i}")
      for i, (x, y, z) in enumerate(((bptf, bap18, pair), (pair, rbbp4, trimer),
                                    (trimer, motor, assembled), (assembled, me3, bound)))),
    *(RemodelerAccess(pool=s).named(f"nurf_access_{i}") for i, s in enumerate(states[:-1])),
    NurfHydrolysis(docked=bound, atp=atp_c, adp=adp_c, pi=phosphate_c),
)


# SMARCA1 (UniProt P28370, RHEA:13065) supplies the nucleus pool read by NurfContact.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SMARCA1", motor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# BACC1 (UniProt Q8IXM2, GO:0016589) supplies the nucleus pool read by NurfContact.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_bacc1 = expression_sources.replace_supply(
    parts, "BACC1", bap18, route="nuclear", existing_message=True,
)
parts = expression_birth_bacc1.parts
start.update(expression_birth_bacc1.start)


# BPTF (UniProt Q12830) supplies the nucleus pool read by NurfContact.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_bptf = expression_sources.replace_supply(
    parts, "BPTF", bptf, route="nuclear", existing_message=True,
)
parts = expression_birth_bptf.parts
start.update(expression_birth_bptf.start)
