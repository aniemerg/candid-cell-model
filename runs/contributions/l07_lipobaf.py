"""Insulin-responsive BAF60c delivery feeds the USF1-MED17 FASN locus.

OPM-Q99707-Q6STE5. PMID 23219531 identifies atypical PKC zeta/lambda
as S247 kinase in hepatic systems. Select human PRKCI (lambda ortholog),
separate from junctional PARD6 complexes. No methionine synthase role.
Assume resident USF1 already permissively modified. Use the transferable
SMARCA4 module of l07_pbaf for effective lipoBAF assembly, buffering
remaining partners. No new BRG1 supply. Assume rapid BAF60c import.

At equal insulin, CK2 and Mediator inputs compare FASN RNA, apo dimer
maturation and palmitate with variable cytosolic BAF60c. Count one
BAF60c phosphate through exchange and one MED17 unit per occupied
site. Commit one additional ATP per effective remodeling. Enhanced
sites return to the original MED17 state as the accessibility gain fades.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount
from runs.contributions import l07_med17 as med
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import gbaf, RemodelerAccess
from runs.contributions.l07_shp_t55 import HepaticPkcz
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class InsulinImport(HepaticPkcz):
    source = "PMID 23219531. Borrow 1 U INSR midpoint from MED17 and PKC-zeta unit transfer."


class LipoAssembly(BAF45Binding):
    source = "Assume BAF60c exchanges into a competent complex at 1/(U T) and leaves at 0.5/T."


class FasnOpening(Component):
    source = (
        "Assume rapid promoter sampling at 1/(U² T) including ATP, "
        "2 T mean open interval. Use twofold output after remodeling."
    )
    enzyme: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    enhanced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    remodel = cycle(rate=k * enzyme * basal * atp,
                    per_cycle=[move(1, basal, enhanced), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)
    relax = flow(source=enhanced, target=basal, rate=off * enhanced)


class FasnEnhanced(med.MNTTemplate):
    source = "Assume twice the basal completion weight only for the remodelled fraction."
    transcribe = flow(source=external("implicit_nucleotides"), target=med.MNTTemplate.message,
                      rate=2 * med.ac.elongation.turnover * med.MNTTemplate.productive
                      * med.MNTTemplate.available / (med.MNTTemplate.actb + med.MNTTemplate.aldh2 + 1 * U),
                      publish_total=True)


kinase = cell.stock(cytosol, "insr_responsive_prkci", U)
incoming = cell.stock(cytosol, "hepatic_baf60c", U)
marked = cell.stock(nucleus, "s247p_baf60c", U)
assembled = cell.stock(nucleus, "lipobaf_s247p_baf60c", U)
enhanced = cell.stock(nucleus, "remodeled_fasn_usf1_med17", U)
parts: tuple[Component, ...] = (
    synthesis(kinase, 0 * U / T, source="Optional hepatic atypical PKC input."),
    degradation(kinase, 0.1 / T, source="Borrow PKC-zeta 10 T lifetime."),
    InsulinImport(receptor=med.insr, competent=kinase, client=incoming, tagged=marked,
                  atp=med.ck.atp_c, adp=med.ck.adp_c),
    LipoAssembly(scaffold=gbaf, partner=marked, assembled=assembled),
    RemodelerAccess(pool=med.bound).named("med17_bound_access"),
    FasnOpening(enzyme=assembled, basal=med.bound, enhanced=enhanced, atp=med.ck.atp_c,
                adp=med.ck.adp_c, pi=phosphate_c),
    FasnEnhanced(productive=med.ac.productive, actb=med.tx.actb_available,
                 aldh2=med.tx.aldh2_available, available=enhanced, message=med.message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, incoming, marked, assembled, enhanced)}
