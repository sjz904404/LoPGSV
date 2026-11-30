"""Sequencing platform profiles.

A profile is the set of platform dependent defaults of one run.  It is
selected by the name of the sequencing platform given with --seq-platform.

The platforms do not each have their own profile: several of them share
one.  Cyclone data is handled like ONT data, because the two behave the
same way in every respect the tool cares about.
"""

# The profiles that exist.
PROFILE_HIFI = "hifi"
PROFILE_ONT = "ont"

# Every platform that can be given with --seq-platform, mapped to the
# profile that governs its parameters.
PLATFORM_TO_PROFILE = {
    "hifi": PROFILE_HIFI,
    "ont": PROFILE_ONT,
    "cyclone": PROFILE_ONT,
}

# The platforms that can be given with --seq-platform.
PLATFORMS = tuple(PLATFORM_TO_PROFILE)

# The profiles the platform names are drawn from.
PROFILES = (PROFILE_HIFI, PROFILE_ONT)


def profile_of(platform):
    """The profile that governs the given platform.

    An unknown platform is an error rather than a silent fallback: a
    typo in the platform name must not quietly change the behaviour of
    the run.
    """
    try:
        return PLATFORM_TO_PROFILE[platform]
    except KeyError:
        raise ValueError(
            f"Unknown sequencing platform: {platform!r} "
            f"(known: {', '.join(PLATFORMS)})"
        )


def is_hifi_profile(profile):
    """Whether the profile uses the HiFi criteria and defaults."""
    return profile == PROFILE_HIFI
