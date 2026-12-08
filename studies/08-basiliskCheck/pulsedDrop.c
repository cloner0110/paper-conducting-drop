/**
# Axisymmetric leaky-dielectric drop in a pulsed uniform electric field

A drop (phase 1, f = 1) of radius a sits midway between two plane
electrodes. The field E is switched on at t = 0 and the electrodes are
grounded at t = tp. Charge transport follows the Taylor--Melcher leaky
dielectric model with the charge-conservative scheme of Lopez-Herrera,
Popinet and Herrada (2011): the charge density is advected with the
flow ([tracer.h](/src/tracer.h)) and ohmic conduction is solved
implicitly together with Gauss's law
([ehd/implicit.h](/src/ehd/implicit.h)). The electric force is the
divergence of the Maxwell stress ([ehd/stress.h](/src/ehd/stress.h)).
Surface tension uses height-function curvature
([tension.h](/src/tension.h)).

Only a quarter of the meridian plane is computed: x >= 0 is the
direction of the field (x = 0 is the mid-plane of the drop, where the
potential is zero by antisymmetry) and y >= 0 is the radial direction.
The electrode is at x = L0, so the electrode gap is 2 L0.

## Units

Lengths are scaled by a, densities by the ambient density, stresses by
gamma/a and permittivities by the ambient permittivity. Time is in
units of the inertio-capillary time t_ic = sqrt(rho_c a^3/gamma), so
the ambient viscosity is the Ohnesorge number and the field is
sqrt(CaE).

## Parameters

Given on the command line as key=value.

| key     | meaning                                              | default |
|---------|------------------------------------------------------|---------|
| level   | maximum refinement level                             | 9       |
| minlevel| minimum refinement level                             | 4       |
| L0      | half electrode gap (domain size)                     | 10      |
| Oh      | Ohnesorge number mu_c/sqrt(rho_c gamma a)            | 3.1623  |
| lambda  | viscosity ratio mu_d/mu_c                            | 1       |
| rhor    | density ratio rho_d/rho_c                            | 1       |
| CaE     | electric capillary number eps_c E^2 a/gamma          | 0       |
| R       | conductivity ratio K_d/K_c                           | 2.5     |
| S       | permittivity ratio eps_d/eps_c                       | 2       |
| Kc      | ambient conductivity (eps_c/t_ic units)              | 3.1623  |
| tp      | pulse duration (field off for t > tp)                | 1e30    |
| tend    | end time                                             | 50      |
| P2      | initial shape r = a0 (1 + P2 P2(cos theta))          | 0       |
| mix     | 0 arithmetic, 1 harmonic face average of eps and K   | 0       |
| ferr    | adaptation tolerance on f                            | 1e-4    |
| uerr    | velocity tolerance, relative to the maximum velocity | 1e-3    |
| ufloor  | smallest velocity scale used with uerr               | 1e-6    |
| phierr  | adaptation tolerance on the potential divided by E   | 1e-3    |
| tol     | multigrid tolerance                                  | 1e-5    |
| dtout   | interval of the log                                  | 0.05    |
| dtshape | interval of interface and restart output             | 1       |
| autostop| 1 stops the run once the outcome is clear            | 0       |
| tafter  | time with more than one drop that counts as breakup  | 1       |
| dtvtk   | interval of ParaView output (0 or unset: none)       | none    |
| vtkbox  | only cells with x, y < vtkbox are written            | 4       |

## Output

`log` has one line per dtout with columns t, dt, L, B, D, nDrops,
volume/(4 pi/3), kinetic energy, max |u|, charge in x > 0 per radian,
and the multigrid iterations for p and phi. L and B are the
half-length along the field and the equatorial radius, taken from the
height-function interface positions, and D = (L - B)/(L + B).
`shape-<t>` holds the interface segments and `restart` a dump of the
last state.

With autostop=1 the run ends as soon as the outcome is clear and
`outcome` holds one line: "breakup t" when more than one drop has
existed for tafter (t is the first split; a pinch-off at the symmetry
plane x = 0 counts, although nDrops in `log` stays 1), "relaxed t" when the field
is off and |D| has stayed below 0.05 for 3 time units (longer than the
period of the shape oscillation, about 2.9), "steady t D" when the
field is still on and D has stopped changing (no breakup), or
"undecided t D" when tend is reached first.

With dtvtk > 0, `vtk/drop_NNNN.vtk` (legacy VTK, cell data f, p, phi,
rhoe, u and E near the drop) and `vtk/drop.vtk.series` are written;
ParaView opens the series with the right times.
*/

/**
Events with the same name run in the reverse order of their
definition. ehd/stress.h must come before tension.h, so that the
defaults event of iforce.h allocates the acceleration field and sets
it to zero. In the other order stress.h allocates it without
initialising it and the first projection returns NaN. */

#include "axi.h"
#include "navier-stokes/centered.h"
#include "ehd/implicit.h"
#include "ehd/stress.h"
#include "two-phase.h"
#include "tension.h"
#include "tracer.h"
#include "tag.h"

scalar * tracers = {rhoe};

int maxlevel = 9, minlevel = 4, mix = 0;
double Lbox = 10., Oh = 3.1623, lambda = 1., rhor = 1., CaE = 0.;
double Rk = 2.5, Se = 2., Kc = 3.1623, tp = 1e30, tend = 50., P2amp = 0.;
double fTol = 1e-4, uTol = 1e-3, uFloor = 1e-6, phiTol = 1e-3, tol = 1e-5, dtout = 0.05, dtshape = 1.;
int autostop = 0;
double tAfter = 1., vtkBox = 4.;
/* Basilisk evaluates event increments before main() reads the arguments,
   so the default interval must be non-zero: 1e30 means no output. */
double dtvtk = 1e30;
double E0 = 0.;

/**
The field is on for t <= tp. Afterwards both electrodes are grounded
and the interfacial charge relaxes by conduction. */

#define EFIELD (t <= tp ? E0 : 0.)

phi[left]   = dirichlet (0.);
phi[right]  = dirichlet (EFIELD*x);
phi[top]    = dirichlet (EFIELD*x);

uf.n[left]   = 0.;
uf.n[right]  = 0.;
uf.n[top]    = 0.;
uf.n[bottom] = 0.;

static void read_args (int argc, char * argv[])
{
  for (int i = 1; i < argc; i++) {
    char key[64];
    double v;
    if (sscanf (argv[i], "%63[^=]=%lf", key, &v) != 2) {
      fprintf (stderr, "pulsedDrop: cannot read argument '%s'\n", argv[i]);
      exit (1);
    }
    if      (!strcmp (key, "level"))    maxlevel = v;
    else if (!strcmp (key, "minlevel")) minlevel = v;
    else if (!strcmp (key, "L0"))       Lbox = v;
    else if (!strcmp (key, "Oh"))       Oh = v;
    else if (!strcmp (key, "lambda"))   lambda = v;
    else if (!strcmp (key, "rhor"))     rhor = v;
    else if (!strcmp (key, "CaE"))      CaE = v;
    else if (!strcmp (key, "R"))        Rk = v;
    else if (!strcmp (key, "S"))        Se = v;
    else if (!strcmp (key, "Kc"))       Kc = v;
    else if (!strcmp (key, "tp"))       tp = v;
    else if (!strcmp (key, "tend"))     tend = v;
    else if (!strcmp (key, "P2"))       P2amp = v;
    else if (!strcmp (key, "mix"))      mix = v;
    else if (!strcmp (key, "ferr"))     fTol = v;
    else if (!strcmp (key, "uerr"))     uTol = v;
    else if (!strcmp (key, "ufloor"))   uFloor = v;
    else if (!strcmp (key, "phierr"))   phiTol = v;
    else if (!strcmp (key, "tol"))      tol = v;
    else if (!strcmp (key, "dtout"))    dtout = v;
    else if (!strcmp (key, "dtshape"))  dtshape = v;
    else if (!strcmp (key, "autostop")) autostop = v;
    else if (!strcmp (key, "tafter"))   tAfter = v;
    else if (!strcmp (key, "dtvtk"))    dtvtk = v;
    else if (!strcmp (key, "vtkbox"))   vtkBox = v;
    else {
      fprintf (stderr, "pulsedDrop: unknown parameter '%s'\n", key);
      exit (1);
    }
  }
}

int main (int argc, char * argv[])
{
  read_args (argc, argv);
  E0 = sqrt (CaE);

  size (Lbox);
  origin (0., 0.);
  init_grid (1 << minlevel);

  rho1 = rhor, rho2 = 1.;
  mu1 = lambda*Oh, mu2 = Oh;
  f.sigma = 1.;
  TOLERANCE = tol;
  DT = dtout;

  FILE * fp = fopen ("parameters", "w");
  fprintf (fp, "level %d\nminlevel %d\nL0 %g\nOh %g\nlambda %g\nrhor %g\n"
	   "CaE %g\nR %g\nS %g\nKc %g\ntp %g\ntend %g\nP2 %g\nmix %d\n"
	   "ferr %g\nuerr %g\nufloor %g\nphierr %g\ntol %g\n",
	   maxlevel, minlevel, Lbox, Oh, lambda, rhor, CaE, Rk, Se, Kc,
	   tp, tend, P2amp, mix, fTol, uTol, uFloor, phiTol, tol);
  fprintf (fp, "autostop %d\ntafter %g\ndtvtk %g\nvtkbox %g\n",
	   autostop, tAfter, dtvtk, vtkBox);
  fprintf (fp, "ReE %g\ntauE %g\n", CaE/(Kc*Oh), (Se + 2.)/(Kc*(Rk + 2.)));
  fclose (fp);

  if (dtvtk > 0. && dtvtk < 1e29)
    system ("mkdir -p vtk");
  else
    dtvtk = 1e30;

  run();
}

/**
## Initial condition

The initial shape is r = a0 (1 + P2 P2(cos theta)), with a0 chosen so
that the volume equals that of the unit sphere exactly. */

static double shape (double x, double y)
{
  double r = sqrt (sq(x) + sq(y));
  double mu = r > 0. ? x/r : 1.;
  double a0 = pow (1. + 3.*sq(P2amp)/5. + 2.*cube(P2amp)/35., -1./3.);
  return a0*(1. + P2amp*(3.*sq(mu) - 1.)/2.) - r;
}

event init (t = 0)
{
  if (!restore (file = "restart")) {
    refine (fabs (shape (x, y)) < 0.2 && level < maxlevel);
    fraction (f, shape (x, y));
    foreach() {
      phi[] = E0*x;
      rhoe[] = 0.;
    }
  }
}

/**
## Electrical properties

The permittivity and conductivity are set on faces from the face
average of f, after the interface has been advected and before the
charge equation is solved, so the potential and the Maxwell stress
use the same properties. The metric factor fm is included. */

event tracer_advection (i++)
{
  foreach_face() {
    double ff = clamp ((f[] + f[-1])/2., 0., 1.);
    double e, k;
    if (mix) {
      e = 1./(ff/Se + (1. - ff));
      k = Kc/(ff/Rk + (1. - ff));
    }
    else {
      e = ff*Se + (1. - ff);
      k = Kc*(ff*Rk + (1. - ff));
    }
    epsilon.x[] = e*fm.x[];
    K.x[] = k*fm.x[];
  }
}

/**
## Diagnostics */

event logfile (t = 0; t += dtout; t <= tend)
{
  scalar xpos[], ypos[];
  position (f, xpos, {1, 0});
  position (f, ypos, {0, 1});
  double L = statsf (xpos).max, B = statsf (ypos).max;

  scalar m[];
  foreach()
    m[] = f[] > 1e-3;
  int nd = tag (m);

  double vol = 0., ke = 0., umax = 0., q = 0.;
  foreach (reduction(+:vol) reduction(+:ke) reduction(max:umax)
	   reduction(+:q)) {
    vol += f[]*dv();
    double u2 = sq(u.x[]) + sq(u.y[]);
    ke += 0.5*rho(f[])*u2*dv();
    if (u2 > sq(umax))
      umax = sqrt (u2);
    q += rhoe[]*dv();
  }

  static FILE * fp = NULL;
  if (!fp) {
    fp = fopen ("log", "a");
    fprintf (fp, "# t dt L B D nDrops vol ke umax q mgp mgphi\n");
  }
  double D = (L - B)/(L + B);
  fprintf (fp, "%.6g %.4g %.8g %.8g %.8g %d %.10g %.6g %.6g %.8g %d %d\n",
	   t, dt, L, B, D, nd, 3.*vol, ke, umax, q, mgp.i, mgphi.i);
  fflush (fp);

  /**
  Automatic stop. Breakup is decided when more than one drop has
  existed without interruption for tAfter (a fragment that merges back
  resets the clock). Relaxation is decided once the field is off and
  |D| has stayed below 0.05 for 3 time units, far from any state that
  can still break. */

  if (autostop) {

    /**
    The domain holds half of the drop (x >= 0). A pinch-off at the
    symmetry plane x = 0 leaves one drop in the domain and its mirror
    image outside, so tag() counts one drop. Such a split shows as
    ambient fluid at the centre (f < 0.5 at the origin) and counts as
    a split here. */

    bool split = nd > 1 || interpolate (f, 1e-6*L0, 1e-6*L0) < 0.5;
    static double tsplit = -1., tbig = 0.;
    if (fabs (D) > 0.05 || split)
      tbig = t;
    if (split && tsplit < 0.)
      tsplit = t;
    else if (!split)
      tsplit = -1.;

    /**
    A steady state under the field is decided when D has changed by
    less than 0.003 over the last 5 time units, with D < 0.4 and the
    field still on. Steady shapes of a conducting drop have D below about
    0.3, well under the deformation at which a drop breaks after
    switch-off (study b21), so the outcome is no breakup. */

    static double tb[4096], Db[4096];
    static int nb = 0;
    tb[nb % 4096] = t, Db[nb % 4096] = D, nb++;
    bool steady = t <= tp && t > 5. && !split && D < 0.4;
    for (int j = 0; j < min (nb, 4096) && steady; j++)
      if (t - tb[j] <= 5. && fabs (Db[j] - D) > 0.003)
	steady = false;
    if (steady && t - tb[nb > 4096 ? nb % 4096 : 0] < 5.)
      steady = false; // not yet 5 time units of history

    char line[80] = "";
    if (tsplit >= 0. && t >= tsplit + tAfter)
      sprintf (line, "breakup %g", tsplit);
    else if (t > tp && !split && t - tbig > 3.)
      sprintf (line, "relaxed %g", t);
    else if (steady)
      sprintf (line, "steady %g %g", t, D);
    if (line[0]) {
      FILE * fo = fopen ("outcome", "w");
      fprintf (fo, "%s\n", line);
      fclose (fo);
      dump (file = "restart");
      return 1;
    }
  }
}

event shapes (t = 0; t += dtshape; t <= tend)
{
  char name[80];
  sprintf (name, "shape-%g", t);
  FILE * fp = fopen (name, "w");
  output_facets (f, fp);
  fclose (fp);
  dump (file = "restart");
}

/**
## ParaView output

Legacy VTK files with one quadrilateral per leaf cell (corners
repeated), for cells with x, y < vtkBox, and a .vtk.series file that
gives ParaView the time of each file. */

#define INBOX (x - Delta/2. < vtkBox && y - Delta/2. < vtkBox)

static void write_vtk (const char * name)
{
  FILE * fp = fopen (name, "w");
  int n = 0;
  foreach (serial)
    if (INBOX)
      n++;
  fprintf (fp, "# vtk DataFile Version 2.0\npulsedDrop t = %g\nASCII\n"
	   "DATASET UNSTRUCTURED_GRID\nPOINTS %d float\n", t, 4*n);
  foreach (serial)
    if (INBOX) {
      double d = Delta/2.;
      fprintf (fp, "%g %g 0\n%g %g 0\n%g %g 0\n%g %g 0\n",
	       x - d, y - d, x + d, y - d, x + d, y + d, x - d, y + d);
    }
  fprintf (fp, "CELLS %d %d\n", n, 5*n);
  for (int j = 0; j < n; j++)
    fprintf (fp, "4 %d %d %d %d\n", 4*j, 4*j + 1, 4*j + 2, 4*j + 3);
  fprintf (fp, "CELL_TYPES %d\n", n);
  for (int j = 0; j < n; j++)
    fputs ("9\n", fp);
  fprintf (fp, "CELL_DATA %d\n", n);
  for (scalar s in {f, p, phi, rhoe}) {
    fprintf (fp, "SCALARS %s float 1\nLOOKUP_TABLE default\n", s.name);
    foreach (serial)
      if (INBOX)
	fprintf (fp, "%g\n", s[]);
  }
  fprintf (fp, "VECTORS u float\n");
  foreach (serial)
    if (INBOX)
      fprintf (fp, "%g %g 0\n", u.x[], u.y[]);
  fprintf (fp, "VECTORS E float\n");
  foreach (serial)
    if (INBOX)
      fprintf (fp, "%g %g 0\n", - (phi[1] - phi[-1])/(2.*Delta),
	       - (phi[0,1] - phi[0,-1])/(2.*Delta));
  fclose (fp);
}

event vtk (t = 0; t += dtvtk; t <= tend)
{
  static int nvtk = 0;
  static double tvtk[100000];
  if (dtvtk > 1e29 || nvtk >= 100000)
    return 0;
  char name[80];
  sprintf (name, "vtk/drop_%04d.vtk", nvtk);
  write_vtk (name);
  tvtk[nvtk++] = t;
  FILE * fp = fopen ("vtk/drop.vtk.series", "w");
  fprintf (fp, "{\n  \"file-series-version\" : \"1.0\",\n  \"files\" : [\n");
  for (int j = 0; j < nvtk; j++)
    fprintf (fp, "    { \"name\" : \"drop_%04d.vtk\", \"time\" : %g }%s\n",
	     j, tvtk[j], j < nvtk - 1 ? "," : "");
  fprintf (fp, "  ]\n}\n");
  fclose (fp);
}

event stop (t = tend)
{
  dump (file = "restart");
  if (autostop) {
    FILE * fo = fopen ("outcome", "w");
    scalar xpos[], ypos[];
    position (f, xpos, {1, 0});
    position (f, ypos, {0, 1});
    double L = statsf (xpos).max, B = statsf (ypos).max;
    fprintf (fo, "undecided %g %g\n", t, (L - B)/(L + B));
    fclose (fo);
  }
}

/**
## Mesh adaptation

The interface is kept at the maximum level. The velocity and the
potential (scaled by the field) set the mesh elsewhere. The velocity
tolerance is relative to the current maximum velocity (with a floor
uFloor), because the flows of interest range over several orders of
magnitude. An absolute tolerance of 1e-4 made the relaxation of a drop
with D0 = 0.049 6 to 10% too slow (study b00). */

event adapt (i++)
{
  double umax = 0.;
  foreach (reduction(max:umax)) {
    double u2 = sq(u.x[]) + sq(u.y[]);
    if (u2 > umax)
      umax = u2;
  }
  double ut = uTol*max (sqrt (umax), uFloor);
  scalar phin[];
  double es = E0 > 0. ? E0 : 1.;
  foreach()
    phin[] = phi[]/es;
  adapt_wavelet ({f, u.x, u.y, phin}, (double[]){fTol, ut, ut, phiTol},
		 maxlevel, minlevel);
}
