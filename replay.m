% Regenerate 60 plotted dots of Figure 1d of Zhang, Redington, Gong, Communications Biology 4, 924 (2021)
% (doi 10.1038/s42003-021-02452-z) and compare them with the values read from the article PDF.
% Runs in MATLAB and in GNU Octave.
%
% MATLAB's default generator (a fresh session, or rng('default')) is the Mersenne Twister seeded with
% 5489. Octave has no rng('default'), so the same state is loaded from mt19937_seed5489_state.txt
% (624 state words plus the position word, as Octave expects); the first two draws are then 0.8147
% and 0.9058, MATLAB's well-known first values.
%
% Tolerance: a dot position in a PDF has no printed digits (coordinates are stored to 0.001 pt, which
% is 0.00076 %), so the comparison allows TOL = 0.003 % of FRET efficiency.

TOL = 0.003;
if exist('OCTAVE_VERSION', 'builtin')
  rand('state', load('mt19937_seed5489_state.txt'));
else
  rng('default');
end
u = rand(1186, 1);                     % draws 0 to 1185 of the stream (u(k+1) is draw k)

fid = fopen('Communications-Biology-2021-PMC8322158-10.1038--s42003-021-02452-z-calcium-sensor-fret-dots.csv');
D = textscan(fid, '%s %s %s %f %f %f %f %f', 'Delimiter', ',', 'HeaderLines', 1);   % figure,colour,variant,dot,draw_order,x,y,value
fclose(fid);
fid = fopen('groups.csv');
G = textscan(fid, '%s %s %f %s %f %f %f %f', 'Delimiter', ',', 'HeaderLines', 1);   % colour,variant,seed,generator,first,n,lo,hi
fclose(fid);

total = 0; ok = 0; worst = 0;
for k = 1:numel(G{1})
  first = G{5}(k); n = G{6}(k); lo = G{7}(k); hi = G{8}(k);
  gen = lo + (hi - lo) * u(first + 1 : first + n);
  sel = find(strcmp(D{2}, G{1}{k}) & strcmp(D{3}, G{2}{k}));
  pub = D{8}(sel);
  d = pub - gen;
  total = total + n; ok = ok + sum(abs(d) <= TOL); worst = max(worst, max(abs(d)));
  printf('%-6s %-5s draws %4d-%4d: largest |published - generated| %.5f %%\n', G{1}{k}, G{2}{k}, first, first + n - 1, max(abs(d)));
end
printf('%d of %d dots of Figure 1d reproduced by seed 5489 uniform draws (largest |published - generated| %.5f %%, tolerance %g %%)\n', ok, total, worst, TOL);
