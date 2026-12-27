"""The chapter's fictional history: a job starts, its cell divides, the job completes."""

from cellmodel import amol, s, unit

from .job import Holdings, World, complete, divide, start_job

fL = unit("fL")

start = World(
    cells={
        "P": Holdings(
            volume=4 * fL,
            tracer=12 * amol,  # dissolved tracer
            free=6,  # six free pieces, no finished pieces
            carriers=frozenset({"k7"}),  # one carrier
        )
    }
)

# Event: start job J at 1 s. It is due at 5 s, exactly once.
at_1s = start_job(start, "J", carrier="k7", due=5 * s)

# At 2 s a scheduled change replaces P with two daughters. The run author supplies the split.
at_2s = divide(
    at_1s,
    "P",
    into={
        "L": Holdings(
            volume=1 * fL,
            tracer=3 * amol,  # proportional to volume
            free=1,  # a chosen whole allocation
            held=1,  # follows the carrier
            carriers=frozenset({"k7"}),  # one destination
        ),
        "R": Holdings(volume=3 * fL, tracer=9 * amol, free=4),
    },
)

# At 5 s the job is due. It is delivered to whoever owns k7 now.
at_5s = complete(at_2s, "J")
