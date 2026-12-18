function nfe_intermediate(ptype, v0, nel, ng1, custom)

if nargin < 1, ptype = 0; end
if nargin < 2, v0 = 0.5; end
if nargin < 3, nel = 2; end
if nargin < 4, ng1 = 7; end
if nargin < 5, custom = []; end

names = {'cosine', 'square well/barrier', 'gaussian', 'custom list'};
P = struct('type', ptype, 'v0', v0, 'custom', custom(:).', 'width', 0.5, 'sigma', 0.1);
ng2 = 3;
nq = 40;
nb1 = 6;
nb2 = 8;
gaptol = 0.05;
ng1 = max(1, min(30, round(ng1)));

fprintf('potential           : %s\n', names{ptype + 1});
fprintf('strength V0         : %.4f\n', v0);
fprintf('electrons per cell  : %.3f\n', nel);
fprintf('1D plane waves      : %d\n', 2*ng1 + 1);
fprintf('2D plane waves      : %d\n\n', (2*ng2 + 1)^2);

kk = linspace(-pi, pi, 401).';
B1 = zeros(numel(kk), nb1);
for i = 1:numel(kk)
    e = solve1d(P, kk(i), ng1);
    B1(i, :) = e(1:nb1).';
end
save_csv('bands1d.csv', [kk/pi, B1], [{'k_over_pi'}, enames(nb1)]);

nk1 = 4000;
k1 = pi*((1:nk1).' - 0.5)/nk1;
EN1 = zeros(nk1, nb1);
for i = 1:nk1
    e = solve1d(P, k1(i), ng1);
    EN1(i, :) = e(1:nb1).';
end
edges1 = linspace(0, 100, 301);
de1 = edges1(2) - edges1(1);
cnt1 = histcounts(EN1(:), edges1);
dos1 = cnt1(:)/(nk1*de1);
Ec1 = edges1(1:end-1).' + de1/2;
save_csv('dos1d.csv', [Ec1, dos1], {'E', 'dos_per_spin_per_cell'});
en1 = sort(EN1(:));
writetable(filling_scan(en1, nk1, 8, gaptol), 'filling1d.csv');

dk = 2e-3;
kq = linspace(0, pi, 201).';
EM = zeros(numel(kq), 6);
for i = 1:numel(kq)
    for b = 1:2
        e0 = band1d(P, kq(i), ng1, b);
        ep = band1d(P, kq(i) + dk, ng1, b);
        em = band1d(P, kq(i) - dk, ng1, b);
        vq = (ep - em)/(2*dk);
        d2 = (ep + em - 2*e0)/dk^2;
        if abs(d2) < 1e-9
            mr = 1e9;
        else
            mr = 2/d2;
        end
        EM(i, 3*b-2:3*b) = [e0, vq, mr];
    end
end
save_csv('effmass1d.csv', [kq/pi, EM], {'k_over_pi', 'E1', 'v1', 'm_ratio1', 'E2', 'v2', 'm_ratio2'});

kw = 0.9*pi;
[~, vec] = solve1d(P, kw, ng1);
nx = 800;
x = 4*(0:nx-1).'/nx;
g = 2*pi*(-ng1:ng1);
ph = exp(1i*x*(kw + g));
psi1 = ph*vec(:, 1);
psi2 = ph*vec(:, 2);
dd = 1:2*ng1;
Vx = 2*cos(2*pi*x*dd)*pot1d(P, dd).';
save_csv('wavefunction1d.csv', [x, Vx, real(psi1), imag(psi1), abs(psi1).^2, real(psi2), imag(psi2), abs(psi2).^2], ...
    {'x', 'V', 're1', 'im1', 'rho1', 're2', 'im2', 'rho2'});

field = 0.5;
dt = 0.02;
steps = floor(3*2*pi/field/dt);
BL = zeros(steps + 1, 4);
t = 0;
k = 0;
xb = 0;
BL(1, :) = [t, k/pi, xb, vel1d(P, k, ng1)];
for i = 1:steps
    kmid = k + 0.5*field*dt;
    vb = vel1d(P, kmid, ng1);
    xb = xb + vb*dt;
    k = k + field*dt;
    t = t + dt;
    BL(i + 1, :) = [t, k/pi, xb, vb];
end
save_csv('bloch_oscillation.csv', BL, {'t', 'k_over_pi', 'x', 'v'});

CV = zeros(12, 8);
for ng = 1:12
    ea = solve1d(P, pi, ng);
    eb = solve1d(P, 0.3*pi, ng);
    CV(ng, :) = [ng, 2*ng + 1, ea(1:3).', eb(1:3).'];
end
save_csv('convergence1d.csv', CV, {'ng', 'plane_waves', 'E1_kpi', 'E2_kpi', 'E3_kpi', 'E1_k03pi', 'E2_k03pi', 'E3_k03pi'});

e = solve1d(P, pi, ng1);
fprintf('1D gap E2-E1 at k=pi : %.6f\n', e(2) - e(1));
fprintf('1D gap E4-E3 at k=pi : %.6f\n', e(4) - e(3));
e = solve1d(P, 0, ng1);
fprintf('1D gap E3-E2 at k=0  : %.6f\n', e(3) - e(2));
fprintf('1D gap E5-E4 at k=0  : %.6f\n', e(5) - e(4));
[flag, ef1, gap1] = occupancy(en1, nk1, nel, gaptol);
if flag >= 0
    fprintf('1D filling           : E_F=%.4f  gap=%.4f  -> %s\n', ef1, gap1, ternary(flag, 'insulator', 'metal'));
end
fprintf('\n');

figure(1);
clf;
subplot(2, 3, 1);
plot(kk/pi, B1);
xlabel('k/\pi');
ylabel('E');
title('1D bands, reduced zone');
subplot(2, 3, 2);
plot(Ec1, dos1);
xlabel('E');
ylabel('DOS per spin per cell');
title('1D density of states');
subplot(2, 3, 3);
plot(kq/pi, EM(:, 2), kq/pi, EM(:, 5));
xlabel('k/\pi');
ylabel('v');
title('Group velocity, bands 1 and 2');
legend('band 1', 'band 2');
subplot(2, 3, 4);
rho1 = abs(psi1).^2;
rho2 = abs(psi2).^2;
Vs = (Vx - min(Vx))/(max(Vx) - min(Vx) + eps)*max([rho1; rho2]);
plot(x, rho1, x, rho2, x, Vs, '--');
xlabel('x/a');
title('|\psi|^2 at k = 0.9\pi, with scaled V');
legend('band 1', 'band 2', 'V (scaled)');
subplot(2, 3, 5);
plot(BL(:, 1), BL(:, 3));
xlabel('t');
ylabel('x');
title('Bloch oscillation');
subplot(2, 3, 6);
plot(CV(:, 2), CV(:, 3:5), '-o');
xlabel('plane waves');
ylabel('E at k = \pi');
title('Convergence');

[V2, m2, n2] = build2d(P, ng2);

corner = [0 0; pi 0; pi pi; 0 0];
np = 40;
S = zeros(0, 1);
KP = zeros(0, 2);
EP = zeros(0, 6);
s0 = 0;
for seg = 1:3
    a = corner(seg, :);
    b = corner(seg + 1, :);
    L = norm(b - a)/pi;
    for i = 0:np-1
        tt = i/np;
        kp = a + tt*(b - a);
        e = solve2d(V2, m2, n2, kp(1), kp(2));
        S(end + 1, 1) = s0 + tt*L;
        KP(end + 1, :) = kp/pi;
        EP(end + 1, :) = e(1:6).';
    end
    s0 = s0 + L;
end
e = solve2d(V2, m2, n2, 0, 0);
S(end + 1, 1) = s0;
KP(end + 1, :) = [0 0];
EP(end + 1, :) = e(1:6).';
save_csv('bands2d_path.csv', [S, KP, EP], [{'s', 'kx_over_pi', 'ky_over_pi'}, enames(6)]);

kqd = pi*((1:nq) - 0.5)/nq;
G = zeros(nq, nq, nb2);
for i = 1:nq
    for j = 1:nq
        e = solve2d(V2, m2, n2, kqd(i), kqd(j));
        G(i, j, :) = e(1:nb2);
    end
end

edges2 = linspace(0, 60, 241);
de2 = edges2(2) - edges2(1);
cnt2 = histcounts(G(:), edges2);
dos2 = cnt2(:)/(nq^2*de2);
Ec2 = edges2(1:end-1).' + de2/2;
save_csv('dos2d.csv', [Ec2, dos2], {'E', 'dos_per_spin_per_cell'});

qi = [nq:-1:1, 1:nq];
Efull = G(qi, qi, :);
kf = -pi + pi*((1:2*nq) - 0.5)/nq;
[KX, KY] = ndgrid(kf/pi, kf/pi);
save_csv('fermi_grid2d.csv', [KX(:), KY(:), reshape(Efull(:, :, 1:4), [], 4)], {'kx_over_pi', 'ky_over_pi', 'E1', 'E2', 'E3', 'E4'});

s2 = sort(G(:));
writetable(filling_scan(s2, nq^2, 6, gaptol), 'filling2d.csv');

e = solve2d(V2, m2, n2, pi, 0);
fprintf('2D gap E2-E1 at X    : %.6f\n', e(2) - e(1));
e = solve2d(V2, m2, n2, pi, pi);
fprintf('2D E1 at M           : %.6f\n', e(1));
[flag, ef2, gap2] = occupancy(s2, nq^2, nel, gaptol);

FP = zeros(0, 3);
if flag >= 0
    fprintf('2D filling           : E_F=%.4f  full gap=%.4f  -> %s\n', ef2, gap2, ternary(flag, 'insulator', 'metal or semimetal'));
    for b = 1:nb2
        C = contourc(kf/pi, kf/pi, Efull(:, :, b).', [ef2 ef2]);
        c = 1;
        while c < size(C, 2)
            npts = C(2, c);
            FP = [FP; b*ones(npts, 1), C(1, c+1:c+npts).', C(2, c+1:c+npts).'];
            c = c + npts + 1;
        end
    end
    if ~isempty(FP)
        save_csv('fermi_surface_points.csv', FP, {'band', 'kx_over_pi', 'ky_over_pi'});
    end
end

kfree = sqrt(2*pi*nel);
th = linspace(0, 2*pi, 361).';
circ = [kfree*cos(th)/pi, kfree*sin(th)/pi];
save_csv('fermi_free_circle.csv', circ, {'kx_over_pi', 'ky_over_pi'});

figure(2);
clf;
subplot(1, 3, 1);
plot(S, EP);
set(gca, 'XTick', [0 1 2 s0], 'XTickLabel', {'\Gamma', 'X', 'M', '\Gamma'});
xlim([0 s0]);
ylabel('E');
title('2D bands along \Gamma-X-M-\Gamma');
grid on;
subplot(1, 3, 2);
hold on;
cols = lines(nb2);
for b = 1:nb2
    idx = FP(:, 1) == b;
    if any(idx)
        plot(FP(idx, 2), FP(idx, 3), '.', 'Color', cols(b, :));
    end
end
plot(circ(:, 1), circ(:, 2), 'k--');
plot([-1 1 1 -1 -1], [-1 -1 1 1 -1], 'k:');
axis equal;
xlim([-1.5 1.5]);
ylim([-1.5 1.5]);
xlabel('k_x/\pi');
ylabel('k_y/\pi');
title('Fermi surface vs free-electron circle');
hold off;
subplot(1, 3, 3);
plot(Ec2, dos2);
xlabel('E');
ylabel('DOS per spin per cell');
title('2D density of states');

end

function save_csv(name, M, vnames)
writetable(array2table(M, 'VariableNames', vnames), name);
end

function c = enames(n)
c = arrayfun(@(b) sprintf('E%d', b), 1:n, 'UniformOutput', false);
end

function r = ternary(cond, a, b)
if cond
    r = a;
else
    r = b;
end
end

function s = sinc_part(P, m)
s = P.width*ones(size(m));
idx = m > 0;
s(idx) = sin(m(idx)*pi*P.width)./(m(idx)*pi);
end

function v = pot1d(P, d)
d = abs(d);
v = zeros(size(d));
switch P.type
    case 0
        v(d == 1) = P.v0;
    case 1
        idx = d > 0;
        v(idx) = P.v0*sin(d(idx)*pi*P.width)./(d(idx)*pi);
    case 2
        v = P.v0*P.sigma*sqrt(2*pi)*exp(-2*pi^2*d.^2*P.sigma^2);
    otherwise
        idx = d >= 1 & d <= numel(P.custom);
        v(idx) = P.custom(d(idx));
end
v(d == 0) = 0;
end

function v = pot2d(P, m, n)
m = abs(m);
n = abs(n);
switch P.type
    case 0
        v = P.v0*double(m + n == 1);
    case 1
        v = P.v0*sinc_part(P, m).*sinc_part(P, n);
    case 2
        v = P.v0*2*pi*P.sigma^2*exp(-2*pi^2*P.sigma^2*(m.^2 + n.^2));
    otherwise
        s = m + n;
        v = zeros(size(s));
        idx = s >= 1 & s <= numel(P.custom);
        v(idx) = P.custom(s(idx));
end
v(m == 0 & n == 0) = 0;
end

function [e, vec] = solve1d(P, k, ng)
idx = (-ng:ng).';
H = pot1d(P, idx - idx.') + diag((k + 2*pi*idx).^2);
H = (H + H.')/2;
if nargout > 1
    [vec, d] = eig(H);
    [e, o] = sort(diag(d));
    vec = vec(:, o);
else
    e = sort(eig(H));
end
end

function [V2, m, n] = build2d(P, ng)
[mm, nn] = ndgrid(-ng:ng, -ng:ng);
m = mm(:);
n = nn(:);
V2 = pot2d(P, m - m.', n - n.');
end

function e = solve2d(V2, m, n, kx, ky)
H = V2 + diag((kx + 2*pi*m).^2 + (ky + 2*pi*n).^2);
e = sort(eig((H + H.')/2));
end

function e = band1d(P, k, ng, b)
kr = k - 2*pi*floor(k/(2*pi) + 0.5);
ev = solve1d(P, kr, ng);
e = ev(b);
end

function v = vel1d(P, k, ng)
d = 2e-3;
v = (band1d(P, k + d, ng, 1) - band1d(P, k - d, ng, 1))/(2*d);
end

function [flag, ef, gap, m] = occupancy(en, nk, nel, gaptol)
m = floor(nel*nk/2 + 0.5);
if m < 1 || m >= numel(en)
    flag = -1;
    ef = NaN;
    gap = NaN;
    m = 0;
    return
end
gap = en(m + 1) - en(m);
ef = 0.5*(en(m + 1) + en(m));
flag = double(gap > gaptol);
end

function T = filling_scan(en, nk, nmax, gaptol)
rows = zeros(0, 6);
for i = 1:round(nmax/0.1)
    nel = 0.1*i;
    [flag, ef, gap, m] = occupancy(en, nk, nel, gaptol);
    if flag < 0
        break
    end
    rows(end + 1, :) = [nel, ef, en(m), en(m + 1), gap, flag];
end
T = array2table(rows, 'VariableNames', {'electrons_per_cell', 'E_F', 'E_top_occupied', 'E_bottom_empty', 'gap', 'insulator'});
end