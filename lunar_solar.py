# lunar_solar.py -- sun at the site, light on the receiver, receiver loss, surroundings
# Loaded by Step 8 of the notebook (keep this file next to the notebook).
# Not a stand-alone script: it uses the inputs (Step 2) and np, say() from Step 1.
# =====================================================================
# 1. SUNLIGHT FILE (SUNLIGHT_FILE, made by LOLA_Data.ipynb Step 7)
#    One polar winter month, every hour: sun elevation and direction, skyline height in the
#    sun's direction (LOLA terrain), share of the sun disk visible. The plant repeats this
#    month. Between the hours the sun elevation, direction and skyline are blended linearly
#    and the visible share is worked out again from them:
#      x = (elevation - skyline) / 0.2665 deg, clipped to [-1, 1]
#      visible = 1 - (arccos(x) - x sqrt(1 - x^2)) / pi
#    The file month (29.53 d) is stretched slightly (< 0.1 %) to n_cycle * dt.
# 2. HELIOSTATS: mirror normal bisects the sun and receiver directions,
#    cosine factor = cos(0.5 arccos(s.r)), r at beta_target_deg elevation; averaged over
#    n_field_az mirrors all round the tower (the sun circles the horizon at the pole).
#    Sun direction s (east, north, up) = (cos el sin az, cos el cos az, sin el), az local.
#    Optional low-sun shading: f_shade = min(1, D/H tan(elevation)) (None = no shading).
# 3. RECEIVER
#    light on receiver = G_sun * visible * cosine factor * f_shade * eta_opt   (per m2 mirror)
#    to the gas        = alpha_rec * light - eps_rec sigma (T_rec^4 - T_space^4) / C_ratio, >= 0
# 4. SURROUNDINGS
#    ground (habitat walls): T_surface = max(T_surf_night, T_surf_noon (visible sin(el))^0.25)
#    radiator sink: horizontal panels, top face sees the sky (+ grazing sun), underside
#    sees the ground: T_top^4 = T_space^4 + alpha_rad G vis sin(el) / (eps sigma),
#    T_bot^4 = eps_ground T_surface^4, T_sink^4 = mean over the radiating faces
# 5. DESIGN MONTH = the file month, repeated. A time step is DARK when the sun is hidden at
#    its midpoint. The longest darkness and the sunrise after it are found here.
# =====================================================================
SUN_RADIUS_DEG = 0.2665            # deg, angular radius of the sun seen from the Moon

# --- 1. Read the sunlight file ----------------------------------------------------------
_sf = np.loadtxt(SUNLIGHT_FILE, delimiter=',')        # lines starting with # are skipped
_t_f, _el_f, _az_f, _sky_f, _vis_f = _sf[:, 0], _sf[:, 1], _sf[:, 3], _sf[:, 4], _sf[:, 5]
T_FILE = t_lunar_exact                                 # h, length of the file month
assert _t_f[0] == 0 and _t_f[-1] < T_FILE <= _t_f[-1] + 2 * np.diff(_t_f).max(), \
    f"{SUNLIGHT_FILE} must cover one synodic month from t = 0"
# close the loop: the month repeats, so the point after the last row is the first row again;
# the sun direction turns one full circle per month (unwrap it so it blends smoothly)
_az_u = np.degrees(np.unwrap(np.radians(_az_f)))
_turns = np.round((_az_u[-1] - _az_u[0]) / 360.0)
_T_X = np.append(_t_f, T_FILE)
_EL_X = np.append(_el_f, _el_f[0])
_SKY_X = np.append(_sky_f, _sky_f[0])
_AZ_X = np.append(_az_u, _az_u[0] + 360.0 * _turns)
P_WIN = n_cycle * dt               # h, simulated month

def _sun_site(t):
    """Elevation (deg), local azimuth (deg), visible share, skyline (deg), (e, n, u) at sim time t."""
    tf = np.mod(np.asarray(t, dtype=float), P_WIN) * (T_FILE / P_WIN)
    el = np.interp(tf, _T_X, _EL_X)
    sky = np.interp(tf, _T_X, _SKY_X)
    az = np.mod(np.interp(tf, _T_X, _AZ_X), 360.0)
    x = np.clip((el - sky) / SUN_RADIUS_DEG, -1, 1)
    vis = 1 - (np.arccos(x) - x * np.sqrt(1 - x * x)) / np.pi
    er, ar = np.radians(el), np.radians(az)
    return el, az, vis, sky, (np.cos(er) * np.sin(ar), np.cos(er) * np.cos(ar), np.sin(er))

def sun_state(t):
    """Sun elevation (deg), azimuth (deg) and visible fraction (0-1) at simulation time t."""
    el, az, vis, _, _ = _sun_site(t)
    return el, az, vis

def sun_visible(t):
    return sun_state(t)[2]

def skyline_at_sun(t):
    """Skyline (LOLA terrain) height in the sun's direction, deg, at simulation time t."""
    return _sun_site(t)[3]

# --- 2. Heliostat field -----------------------------------------------------------------
def cosine_factor(t):
    """Heliostat cosine factor, averaged over the field (0 when the sun is hidden)."""
    _, _, vis, _, (e, n, u) = _sun_site(t)
    b = np.radians(beta_target_deg)
    a = np.linspace(0, 2 * np.pi, int(n_field_az), endpoint=False)    # mirror directions
    e, n, u = (np.asarray(x, dtype=float)[..., None] for x in (e, n, u))
    sr = np.cos(b) * (e * np.sin(a) + n * np.cos(a)) + u * np.sin(b)
    cf = np.cos(0.5 * np.arccos(np.clip(sr, -1, 1))).mean(axis=-1)
    return np.where(vis > 0, cf, 0.0)

def shading_factor(t):
    if heliostat_spacing_ratio is None:
        return np.ones_like(np.asarray(t, dtype=float))
    el = sun_state(t)[0]
    return np.minimum(1.0, heliostat_spacing_ratio * np.tan(np.radians(np.maximum(el, 0.0))))

# --- 3. Receiver ------------------------------------------------------------------------
def solar_intercepted(t):
    """Concentrated sunlight reaching the receiver, per m2 of mirror, W/m2."""
    vis = sun_visible(t)
    return G_sun * eta_opt * cosine_factor(t) * shading_factor(t) * vis

def receiver_loss(T_rec):
    """Radiation loss from the receiver aperture, per m2 of mirror, W/m2."""
    return eps_rec * sigma * (np.asarray(T_rec, dtype=float)**4 - T_space**4) / C_ratio

def solar_flux(t, T_rec):
    """Net heat into the charging gas, per m2 of mirror, W/m2 (0 when the receiver would lose)."""
    absorbed = alpha_rec * solar_intercepted(t)
    return np.where(absorbed > 0, np.maximum(absorbed - receiver_loss(T_rec), 0.0), 0.0)

# --- 4. Surroundings --------------------------------------------------------------------
def T_surface(t):
    """Flat ground temperature (K), in balance with the visible sun."""
    el, _, vis = sun_state(t)
    s = np.where(vis > 0, np.maximum(np.sin(np.radians(el)), 0.0), 0.0) * vis
    return np.maximum(T_surf_night, T_surf_noon * s**0.25)

def T_sink_t(t):
    """Radiator sink temperature (K): horizontal panels, top face to the sky (with the
    grazing sun on it), underside to the ground (rad_sides = 2) or insulated (rad_sides = 1)."""
    el, _, vis = sun_state(t)
    q_sun = alpha_rad * G_sun * np.where(vis > 0, np.maximum(np.sin(np.radians(el)), 0.0), 0.0) * vis
    T_top4 = T_space**4 + q_sun / (emissivity * sigma)
    if rad_sides == 1:
        return T_top4 ** 0.25
    T_bot4 = eps_ground * T_surface(t)**4
    return (0.5 * (T_top4 + T_bot4)) ** 0.25

# --- Speed: each function is calculated once per time step and reused -------------------
def _once_per_time(fn):
    store = {}
    def wrapper(t, *args):
        if args or np.ndim(t) != 0:
            return fn(t, *args)
        key = float(t)
        if key not in store:
            if len(store) > 50000:
                store.clear()
            store[key] = fn(t)
        return store[key]
    wrapper.clear = store.clear
    return wrapper

sun_state, sun_visible, cosine_factor, solar_intercepted, T_surface, T_sink_t = (
    _once_per_time(f) for f in (sun_state, sun_visible, cosine_factor, solar_intercepted,
                                 T_surface, T_sink_t))

# --- 5. Design month: longest darkness and sunrise ---------------------------------------
def _runs(mask):
    """(start, length) of each run of True."""
    m = np.diff(np.concatenate(([0], np.asarray(mask, int), [0])))
    st, en = np.where(m == 1)[0], np.where(m == -1)[0]
    return st, en - st

# dark steps of the month (sun hidden at mid-step) and the longest dark run
_dark_steps = sun_state((np.arange(n_cycle) + 0.5) * dt)[2] <= 0
if not _dark_steps.any():
    raise RuntimeError("The site is never dark: nothing for the TES to carry")
_st, _ln = _runs(np.concatenate((_dark_steps, _dark_steps)))     # twice: runs across the wrap
_keep = _st < n_cycle
_j = np.argmax(np.minimum(_ln[_keep], n_cycle))
i_dark0, n_dark = int(_st[_keep][_j]), int(min(_ln[_keep][_j], n_cycle))
n_lit = n_cycle - n_dark
t_dark0 = i_dark0 * dt                          # h, start of the longest darkness
t_rise = ((i_dark0 + n_dark) % n_cycle) * dt    # h, its end ("sunrise")
n_night, n_day = n_dark, n_lit
t_night, t_day = n_dark * dt, n_lit * dt

def is_dark_step(t):
    """True if the sun is hidden at the middle of the step that starts at t."""
    return bool(sun_visible(t + 0.5 * dt) <= 0)

# --- Site statistics over the month (for the report), on a fine 0.1 h grid --------------
_tg = np.arange(0.0, P_WIN, 0.1)
_el, _, _vis, _sky, _ = _sun_site(_tg)
_cf = cosine_factor(_tg)
_lit = _vis > 0
_sd, _ld = _runs(np.concatenate((~_lit, ~_lit)))
SITE_STATS = dict(illum_fraction=float(_vis.mean()),
                  longest_dark_h=float(min(_ld[_sd < _tg.size].max(), _tg.size) * 0.1),
                  el_min_deg=float(_el.min()), el_max_deg=float(_el.max()),
                  sky_min_deg=float(_sky.min()), sky_max_deg=float(_sky.max()),
                  mean_cosine_lit=float(_cf[_lit].mean()),
                  file_vis_mean=float(_vis_f.mean()),
                  t_dark0=t_dark0, t_rise=t_rise, n_dark=n_dark,
                  dark_hours_month=float(_dark_steps.sum() * dt),
                  lit_fraction_month=float(1 - _dark_steps.mean()))
for _f in (sun_state, sun_visible, cosine_factor, solar_intercepted, T_surface, T_sink_t):
    _f.clear()

say(f"Sunlight from {SUNLIGHT_FILE} ({len(_t_f)} h): sun visible {100*SITE_STATS['illum_fraction']:.1f} % "
    f"of the month (file {100*SITE_STATS['file_vis_mean']:.1f} %), longest darkness "
    f"{SITE_STATS['longest_dark_h']:.0f} h, sun elevation {SITE_STATS['el_min_deg']:.2f} to "
    f"{SITE_STATS['el_max_deg']:.2f} deg, mean cosine factor {SITE_STATS['mean_cosine_lit']:.3f}")
say(f"Design month: {P_WIN:.0f} h, longest darkness {t_night:.0f} h (t = {t_dark0:.0f}-"
    f"{t_dark0 + t_night:.0f} h), sunrise t = {t_rise:.0f} h, dark in total "
    f"{SITE_STATS['dark_hours_month']:.0f} h | radiator sink {T_sink_night:.0f} K")
