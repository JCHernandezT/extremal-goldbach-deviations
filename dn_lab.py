
import csv
import math
from pathlib import Path

try:
    import gmpy2  # type: ignore

    HAS_GMPY2 = True
except ImportError:
    HAS_GMPY2 = False

try:
    from sympy import factorint  # type: ignore

    HAS_SYMPY = True
except ImportError:
    HAS_SYMPY = False


# ============================================================
# Configuration
# ============================================================

TARGET_COUNT = 4_000_000

# True: export all indices, including d_n = 0.
# False: omit only the cases where d_n = 0.
INCLUDE_ZERO_DEVIATIONS = False

OUTPUT_FILE = None  # None = automatically generated filename


# ============================================================
# Prime utilities
# ============================================================

def format_count_slug(count: int) -> str:
    """Convert a count into a readable filename suffix."""
    if count >= 1_000_000 and count % 1_000_000 == 0:
        return f"{count // 1_000_000}M"
    if count >= 1_000 and count % 1_000 == 0:
        return f"{count // 1_000}k"
    return str(count)


def sieve_primes(limit: int) -> tuple[bytearray, list[int]]:
    """Sieve of Eratosthenes up to limit (inclusive)."""
    is_prime = bytearray(b"\x01") * (limit + 1)

    if limit >= 0:
        is_prime[0] = 0
    if limit >= 1:
        is_prime[1] = 0

    for p in range(2, math.isqrt(limit) + 1):
        if is_prime[p]:
            start = p * p
            is_prime[start : limit + 1 : p] = bytearray(
                (limit - start) // p + 1
            )

    primes = [i for i in range(2, limit + 1) if is_prime[i]]
    return is_prime, primes


def is_prime_fast(x: int, is_prime: bytearray) -> bool:
    """Primality test using the sieve whenever possible."""
    if x < 2:
        return False

    if x < len(is_prime):
        return bool(is_prime[x])

    if HAS_GMPY2:
        return bool(gmpy2.is_prime(x))

    d = math.isqrt(x)
    for i in range(2, d + 1):
        if x % i == 0:
            return False

    return True


# ============================================================
# Extremal Goldbach decomposition
# ============================================================

def find_extremal_goldbach(
    s: int,
    upper_b: int,
    is_prime: bytearray
) -> tuple[int, int] | None:
    """
    Find the Goldbach decomposition (a, b) with the largest
    possible prime b, subject to a + b = s and a <= b.
    """
    start_b = min(upper_b, s - 2)

    for b in range(start_b, s // 2 - 1, -1):
        if is_prime[b]:
            a = s - b

            if a <= b and is_prime[a]:
                return a, b

    return None


# ============================================================
# Factorization utilities
# ============================================================

def build_spf(limit: int) -> list[int]:
    """Build a smallest-prime-factor table."""
    spf = list(range(limit + 1))

    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i

    return spf


def format_factorization(
    x: int,
    spf: list[int] | None
) -> str:
    """Return a factorization in readable notation."""
    if x <= 1:
        return str(x)

    if HAS_SYMPY:
        factors = factorint(x)
        return " * ".join(
            f"{p}^{e}" if e > 1 else str(p)
            for p, e in sorted(factors.items())
        )

    factors_count: dict[int, int] = {}
    n = x

    if spf is not None and n < len(spf):
        while n > 1:
            p = spf[n]
            factors_count[p] = factors_count.get(p, 0) + 1
            n //= p

    else:
        while n % 2 == 0:
            factors_count[2] = factors_count.get(2, 0) + 1
            n //= 2

        f = 3
        while f * f <= n:
            while n % f == 0:
                factors_count[f] = factors_count.get(f, 0) + 1
                n //= f
            f += 2

        if n > 1:
            factors_count[n] = factors_count.get(n, 0) + 1

    return " * ".join(
        f"{p}^{e}" if e > 1 else str(p)
        for p, e in sorted(factors_count.items())
    )


# ============================================================
# CSV export
# ============================================================

def export_dn(
    target_count: int = TARGET_COUNT,
    csv_path: Path | None = None,
    include_zero_deviations: bool = True,
) -> Path:
    """
    Compute and export extremal Goldbach deviations.

    Indices:
        n = 2, 3, ..., target_count + 1

    Status values:
        attained:
            d_n = 0

        positive_deviation:
            d_n > 0

        no_decomposition_found:
            No Goldbach decomposition was found.
    """

    if target_count < 1:
        raise ValueError("target_count must be a positive integer.")

    if csv_path is None:
        slug = format_count_slug(target_count)
        suffix = "_all" if include_zero_deviations else "_positive"
        csv_path = Path(f"dn_{slug}{suffix}.csv")

    # We need primes p_2 through p_(target_count + 1).
    n_needed = target_count + 1

    if n_needed < 6:
        limit = 30
    else:
        limit = int(
            n_needed * (
                math.log(n_needed)
                + math.log(math.log(n_needed))
                + 3
            )
        )

    is_prime, primes = sieve_primes(limit)

    while len(primes) < n_needed:
        limit = int(limit * 1.3) + 100
        is_prime, primes = sieve_primes(limit)

    # Optional SPF table for factorization when SymPy is absent.
    spf = (
        build_spf(limit + 2)
        if not HAS_SYMPY and limit <= 5_000_000
        else None
    )

    csv_path.parent.mkdir(parents=True, exist_ok=True)

    written = 0
    attained_count = 0
    positive_count = 0
    missing_count = 0

    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)

        writer.writerow([
            "n",
            "status",
            "p_n",
            "m_min(S_n) | M(S_n)",
            "p_(n-1) - M(S_n) = d_n",
            "d_n",
            "d_n+1 is prime",
            "d_n+1 factorization",
        ])

        for idx in range(1, target_count + 1):

            n = idx + 1
            p_prev = primes[idx - 1]
            p_n = primes[idx]

            s_n = p_n + 1
            r_n = p_n - p_prev + 1

            # Case 1: the extremal bound is attained.
            if r_n <= p_prev and is_prime[r_n]:
                m_min = r_n
                m_max = p_prev
                d_n = 0
                status = "attained"

            # Case 2: search for the extremal decomposition.
            else:
                pair = find_extremal_goldbach(
                    s_n,
                    p_prev,
                    is_prime
                )

                if pair is None:
                    m_min = -1
                    m_max = -1
                    d_n = -1
                    status = "no_decomposition_found"

                else:
                    m_min, m_max = pair
                    d_n = p_prev - m_max
                    status = "positive_deviation"

            # Optionally omit only d_n = 0.
            if d_n == 0 and not include_zero_deviations:
                continue

            # Prepare output fields.
            if d_n < 0:
                d_n_col = ""
                primality_col = "N/A"
                factors_col = ""

            elif d_n == 0:
                # d_n + 1 = 1, which is neither prime nor composite.
                d_n_col = 0
                primality_col = "Neither"
                factors_col = ""

            else:
                d_n_col = d_n
                candidate = d_n + 1

                if is_prime_fast(candidate, is_prime):
                    primality_col = "Yes"
                    factors_col = ""

                else:
                    primality_col = "No"
                    factors_col = format_factorization(
                        candidate,
                        spf
                    )

            writer.writerow([
                n,
                status,
                p_n,
                f"{m_min} | {m_max}",
                f"{p_prev} - {m_max} = {d_n}",
                d_n_col,
                primality_col,
                factors_col,
            ])

            written += 1

            if status == "attained":
                attained_count += 1
            elif status == "positive_deviation":
                positive_count += 1
            else:
                missing_count += 1

    print("\nExport completed.")
    print(f"Output file: {csv_path}")
    print(f"Rows written: {written:,}")
    print(f"Attained bound (d_n = 0): {attained_count:,}")
    print(f"Positive deviations: {positive_count:,}")
    print(f"No decomposition found: {missing_count:,}")
    print(f"gmpy2 available: {HAS_GMPY2}")
    print(f"SymPy available: {HAS_SYMPY}")

    return csv_path


# ============================================================
# Main
# ============================================================

if __name__ == "__main__":
    export_dn(
        target_count=TARGET_COUNT,
        csv_path=OUTPUT_FILE,
        include_zero_deviations=INCLUDE_ZERO_DEVIATIONS,
    )
