## One pass of the Octave routines over the problems of ../published_families.
##
## Usage, in this folder: octave-cli run_octave.m 1 octave_1d.csv
##                        octave-cli run_octave.m 2 octave_2d.csv
## The first argument is the number of dimensions. The second run takes a few hours, mostly in quad2d.
## A third argument k runs only every k-th problem.
1;

function n = evaluations (k)
  ## evaluations (-1) returns the count and starts again; evaluations (k) adds k points
  persistent total = 0;
  persistent started = tic ();
  max_evaluations = 6e6;
  time_limit = 60;
  if (k < 0)
    n = total;
    total = 0;
    started = tic ();
  else
    total += k;
    n = total;
    if (total > max_evaluations)
      error ("evaluation limit");
    endif
    if (toc (started) > time_limit)
      error ("time limit");
    endif
  endif
endfunction

function v = counted1 (f, x)
  evaluations (numel (x));
  v = f (x);
endfunction

function v = counted2 (f, x, y)
  evaluations (numel (x));
  v = f (x, y);
endfunction

function [f, a, b] = one_dim (family, a1, u, t)
  a = 0;
  b = 1;
  switch (family)
    case "oscillatory"
      f = @(x) cos (2*pi*u + a1*x);
    case "product"
      f = @(x) 1 ./ (a1^-2 + (x-u).^2);
    case "corner"
      f = @(x) (1 + a1*x).^-2;
    case "gaussian"
      f = @(x) exp (-a1^2*(x-u).^2);
    case "c0"
      f = @(x) exp (-a1*abs (x-u));
    case "discontinuous"
      f = @(x) ifelse (x > u, 0, exp (a1*x));
    case "f1"
      f = @(x) x.^t .* log (1./x);
    case "f2"
      f = @(x) 4^-t ./ ((x-pi/4).^2 + 16^-t);
    case "f3"
      f = @(x) cos (2^t*sin (x));
      b = pi;
    case "f7"
      f = @(x) abs (x-1/3).^t;
    case "f8"
      f = @(x) abs (x-pi/4).^t;
    case "f9"
      f = @(x) 1 ./ ((x+1+2^-t).*sqrt (1-x.^2));
      a = -1;
    case "f10"
      f = @(x) sin (x).^(t-1);
      b = pi/2;
    case "f11"
      f = @(x) log (1./x).^(t-1);
    case "f12"
      f = @(x) exp (20*(x-1)).*sin (2^t*x);
    case "f13"
      f = @(x) cos (2^t*x)./sqrt (x.*(1-x));
    case "f15"
      f = @(x) x.^2.*exp (-2^-t*x);
      b = Inf;
    case "f16"
      f = @(x) x.^(t-1)./(1+10*x).^2;
      b = Inf;
  endswitch
endfunction

function f = two_dim (family, a, b, u, v)
  switch (family)
    case "oscillatory"
      f = @(x,y) cos (2*pi*u + a*x + b*y);
    case "product"
      f = @(x,y) 1 ./ ((a^-2+(x-u).^2).*(b^-2+(y-v).^2));
    case "corner"
      f = @(x,y) (1 + a*x + b*y).^-3;
    case "gaussian"
      f = @(x,y) exp (-a^2*(x-u).^2 - b^2*(y-v).^2);
    case "c0"
      f = @(x,y) exp (-a*abs (x-u) - b*abs (y-v));
    case "discontinuous"
      f = @(x,y) ifelse (x > u | y > v, 0, exp (a*x + b*y));
  endswitch
endfunction

function v = inner_quadgk (f, x, tol, max_intervals)
  v = zeros (size (x));
  for i = 1:numel (x)
    [v(i), e] = quadgk (@(y) f (x(i)*ones (size (y)), y), 0, 1, "RelTol", tol, "AbsTol", 0,
                        "MaxIntervalCount", max_intervals);
  endfor
endfunction

function [value, err, note] = guarded (routine)
  ## a warning or an error is kept in note
  lasterr ("");
  lastwarn ("");
  try
    [value, err] = routine ();
    note = lastwarn ();
  catch problem
    value = NaN;
    err = NaN;
    note = ["error: " problem.message];
  end_try_catch
endfunction

folder = "../published_families/";
rel_tol = 1e-8;
inner_tol = 1e-10;
slack = 1.0001;
max_intervals = 1e5;
max_tiles = round (5e6 / 15^2);
time_limit = 60;

args = argv ();
dimension = str2double (args{1});
step = 1;
if (numel (args) > 2)
  step = str2double (args{3});
endif
warning ("off", "Octave:language-extension");
## first calls, so that messages from loading the functions are not attributed to a problem
[q, e] = quadgk (@(x) exp (x), 0, 1);
[q, e] = quadcc (@(x) exp (x), 0, 1);
[q, e] = quad2d (@(x,y) x+y, 0, 1, 0, 1);

in = fopen ([folder "problems.csv"]);
fgetl (in);
out = fopen (args{2}, "w");
fprintf (out, "id,set,family,level,routine,value,reported,ok,evals,seconds,note\n");
while (ischar (line = fgetl (in)))
  s = strsplit (strrep (line, '"', ""), ",", "CollapseDelimiters", false);
  if (str2double (s{1}) != dimension || mod (str2double (s{10}), step) != 0)
    continue;
  endif
  z = str2double (s(5:9));   # a1, a2, u1, u2, alpha
  if (dimension == 1)
    [f, a, b] = one_dim (s{3}, z(1), z(3), z(5));
    g = @(x) counted1 (f, x);
    routines = {"quadgk", @() quadgk(g, a, b, "RelTol", rel_tol, "AbsTol", 0, "MaxIntervalCount", max_intervals);
                "quadcc", @() quadcc(g, a, b, [0, rel_tol])};
  else
    f = two_dim (s{3}, z(1), z(2), z(3), z(4));
    g = @(x,y) counted2 (f, x, y);
    h = @(x) inner_quadgk (g, x, inner_tol, max_intervals);
    routines = {"quad2d", @() quad2d(g, 0, 1, 0, 1, "RelTol", rel_tol, "AbsTol", 0, "MaxFunEvals", max_tiles);
                "nested quadgk", @() quadgk(h, 0, 1, "RelTol", rel_tol, "AbsTol", 0, "MaxIntervalCount", max_intervals)};
  endif
  for j = 1:rows (routines)
    evaluations (-1);
    start = tic ();
    [value, err, note] = guarded (routines{j,2});
    seconds = toc (start);
    ok = isempty (note) && isfinite (value) && isfinite (err) && err <= slack*rel_tol*abs (value) ...
         && seconds <= time_limit;
    note = strrep (strrep (note, ",", ";"), "\n", " ");
    fprintf (out, "%s,%s,%s,%s,octave %s,%.17g,%.17g,%d,%d,%.4f,%s\n", s{10}, s{2}, s{3}, s{4}, routines{j,1},
             value, err, ok, evaluations (-1), seconds, note(1:min (end,90)));
  endfor
  fflush (out);
endwhile
fclose (out);
disp (["finished, Octave " version()]);
