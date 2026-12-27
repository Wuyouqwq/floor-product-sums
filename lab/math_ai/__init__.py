"""Math AI research modules."""

# Many exact certificates use assertions as executable proof obligations.
# Python's optimization flag removes them, so it cannot be a valid run mode.
if not __debug__:
    raise RuntimeError(
        "Math AI certificate checks rely on Python assertions. "
        "Remove -O or -OO and unset PYTHONOPTIMIZE, then try again."
    )
