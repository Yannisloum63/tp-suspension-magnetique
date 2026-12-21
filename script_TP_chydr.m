%% TP Suspension magnetique - LQ + filtre de Kalman, LQ + observateur augmente
%  M. Yagoubi - IMT Atlantique
%  Commande Lineaire Quadratique et Filtrage de Kalman - script eleve

clear, close all, clc

 
%% TP Suspension magnetique - LQ + filtre de Kalman, LQ + observateur augmente
%  M. Yagoubi - IMT Atlantique

clear, close all, clc

%% Donnees
tau  = 1e-3;     % constante de temps de la bobine (s)
KI   = 0.1;      % gain tension -> courant (A/V)
ef   = 12.5e-3;  % entrefer nominal (m)
cm   = 1/320;    % coefficient magnetique c/m (SI)
g    = 10;       % pesanteur (m/s^2)
beta = 4000;     % gain du capteur (V/m)

sigv = 0.291/10;    % ecart-type du bruit de mesure (V)
Te   = 1e-3;     % periode du bruit (s)

% Modele non lineaire : X = [I ; z ; dz/dt], U = tension appliquee
f_nl = @(X, U) [(-X(1) + KI*U)/tau;
                X(3);
                -g + cm*X(1)/(ef - X(2))^2];

% Scenario des essais en boucle fermee : r = 1 V a t = 0, d = 0,1 V a t = 0,5 s
t     = (0:1e-4:1)';                 % instants de simulation (s)
nt    = length(t);
r0    = 1;                           % echelon de consigne (V)
dstep = 0.1;                         % echelon de perturbation (V)
td    = 0.5;                         % instant de la perturbation (s)
r     = r0 * ones(nt, 1);            % consigne
d     = dstep * (t >= td);           % perturbation
rng(5)
v = repelem(sigv * randn(1001, 1), 10);   % bruit : une valeur par periode Te ...
v = v(1:nt);                              % ... maintenue pendant 10 pas de calcul

%% ===================== Partie I : modelisation =====================
%% Q1. Point d'equilibre et modele de synthese
I0 = g*ef^2/cm     % 0,5 A : courant d'equilibre 
U0 = I0/KI         % 5 V : tension d'equilibre
aI = cm/ef^2;      % 20 : derivee de d2z/dt2 par rapport a I
az = 2*cm*I0/ef^3; % 1600 : derivee de d2z/dt2 par rapport a z
A  = [-1/tau 0 0; 0 0 1; aI az 0]  % (3 x 3)
B  = [KI/tau; 0; 0] %(3 x 1)
C  = [0 beta 0] %(1 x 3)
Bd = B; % le biais d entre comme la commande
% Controle : I0 = 0,5 A ; U0 = 5 V ; aI = 20 ; az = 1600 ; eig(A) = 40, -40, -1000

%% Q2. Analyse en boucle ouverte
G  = zpk(ss(A, B, C, 0)) %: G(p) sous forme poles-zeros-gain (commandes ss puis zpk)
G0 = dcgain(G) % gain statique (commande dcgain)
pole(G), rank(ctrb(A, B)), rank(obsv(A, C)) % commandabilite et d'observabilite (commandes rank, ctrb, obsv)


%% Q3. Modele augmente (d constant)
Aa = [A Bd; zeros(1, 4)] %(4 x 4)
Ba = [B; 0]; %(4 x 1)
Ca = [C 0]; %(1 x 4)

%% ===================== Partie II : commande LQ =====================
%% Q4. Ponderations de Bryson
ymax = 1;  umax = 2;
Q = C'*C/ymax^2 % ponderation de Bryson sur y = C x
R = 1/umax^2

%% Q5. Gain LQ et gain de precompensation
K  = lqr(A,B,Q,R)   % gain LQ (commande lqr)
Kr = -1/(C*((A - B*K)\B))    % gain de precompensation (y = r en regime permanent)
eig(A - B*K)                        % poles de la boucle fermee

% %% Q6. Simulation du retour d'etat (etat mesure)
% u = -K x + Kr r : entrees [r ; d], sorties [y ; u]
BF_LQ = ss(A-B*K, [B*Kr, Bd], [C; -K], [0 0; Kr 0], ...      %  matrices de la boucle fermee
           'InputName', {'r', 'd'}, 'OutputName', {'y', 'u'});
figure, step(BF_LQ, 0.3), grid on                            % les 4 reponses indicielles
exportgraphics(gcf, 'Q6_step.pdf', 'ContentType', 'vector');
S6 = stepinfo(BF_LQ('y', 'r'), 'SettlingTimeThreshold', 0.05) % a) tr et depassement
[u6, t6] = step(BF_LQ('u', 'r'), 0.3);
max_u = max(abs(u6))                                          % a) max |u|
y_inf_d = dcgain(BF_LQ('y', 'd')) * dstep                     % b) erreur sous d
y_inf_d_theorique = -C*((A - B*K)\Bd)*dstep              % formule de l'enonce

%% ===================== Partie III : filtre de Kalman =====================
%% Q7. Ponderations et gain du filtre de Kalman
V = sigv^2
W = 5^2                      % b_max = 5 V
L = lqe(A, B, C, W, V)       % G = B : le bruit d'état entre comme u
W/V
eig(A - L*C)                        % poles de l'observateur

%% Q8. Test de l'observateur (en parallele du retour d'etat)
% Observateur : entrees [u ; y_m], sortie x estime
Obs = ss(A - L*C, [B L], eye(3), 0);  % A COMPLETER : representation d'etat de l'observateur (commande ss)

% a) Procede commande par l'etat vrai (u = -K x), depart z(0) = 0,25 mm
rng(7)
v8 = repelem(sigv * randn(1001, 1), 10);  v8 = v8(1:nt);
[~, ~, x] = initial(ss(A - B*K, B, C, 0), [0; 2.5e-4; 0], t);
u  = -x * K';                       % commande
ym = x * C' + v8;                   % mesure bruitee
xh = lsim(Obs, [u ym], t);          % etat estime
k  = t > 0.04;                      % apres la convergence
rapport_y = std(beta * (xh(k, 2) - x(k, 2))) / sigv
figure, plot(t, ym/beta, t, x(:, 2), t, xh(:, 2)), xlim([0 0.15]), grid on
legend('mesure y_m/\beta', 'z vrai', 'z estime'), xlabel('t (s)')
exportgraphics(gcf, 'Q8a.pdf', 'ContentType', 'vector');
% b) Vitesse : observateur contre derivee filtree de la mesure
zd_der = lsim(tf([1 0], [2e-3 1]), ym / beta, t);
erreur_vitesse_observateur = std(xh(k, 3) - x(k, 3))
erreur_vitesse_derivee     = std(zd_der(k) - x(k, 3))
% c) Perturbation d = 0,1 V sans bruit : l'estimation est biaisee
x  = lsim(ss(A - B*K, Bd, eye(3), 0), dstep * ones(nt, 1), t);   % sortie = etat
xh = lsim(Obs, [-x*K', x*C'], t);
biais_y = C * (x(end, :) - xh(end, :))'

%% ===================== Partie IV : LQ + filtre de Kalman =====================
%% Q9. Regulateur et boucle fermee
% a) Regulateur : entrees [r ; y_m], sortie u
Ac1 = A - B*K - L*C; Bc1 = [B*Kr, L]; Cc1 = -K; Dc1 = [Kr 0];
% b) Boucle fermee a partir des matrices du rappel : etat [x ; xh],
%    entrees [r ; d ; v], sorties [y ; u]
Abf1 = [A, -B*K; L*C, A - B*K - L*C];
Bbf1 = [B*Kr, Bd, zeros(3,1); B*Kr, zeros(3,1), L];
Cbf1 = [C, zeros(1,3); zeros(1,3), -K];
Dbf1 = [0 0 0; Kr 0 0];
BF1e = ss(Abf1, Bbf1, Cbf1, Dbf1);
eig(Abf1)                           % a comparer aux poles de A-BK et de A-LC
% c) Meme boucle fermee avec connect (signaux nommes)
Reg1 = ss(Ac1, Bc1, Cc1, Dc1, 'InputName', {'r', 'ym'}, 'OutputName', 'u');
Proc = ss(A, [B Bd], C, 0, 'InputName', {'u', 'd'}, 'OutputName', 'y');
Mes  = sumblk('ym = y + v');
BF1 = connect(Proc, Reg1, Mes, {'r','d','v'}, {'y','u'});   % COMPLETÉ: commande connect, entrees {'r','d','v'}, sorties {'y','u'}
pole(BF1)                           % memes poles

%% Q10. Simulation LQ + filtre de Kalman
s1e = lsim(BF1e, [r d zeros(nt,1)], t);   % représentation d'état, sans bruit
s1  = lsim(BF1,  [r d zeros(nt,1)], t);   % connect, sans bruit
s1b = lsim(BF1,  [r d v], t);             % connect, avec bruit
y1  = s1(:, 1);   u1  = s1(:, 2);
y1b = s1b(:, 1);  u1b = s1b(:, 2);
ecart_entre_representations = max(abs(s1e(:) - s1(:)))                      % ~ 0
% a) Echelon de consigne (t < td) et erreur due a d
k1 = t < td;
S10 = stepinfo(y1(k1), t(k1), r0, 'SettlingTimeThreshold', 0.05)
max_u = max(abs(u1(k1)))
erreur_d = y1(end) - r0
erreur_d_theorique = dcgain(BF1('y', 'd')) * dstep
% b) Avec bruit : ecarts-types en regime etabli (t entre 0,2 et 0,5 s)
ks = t > 0.2 & t < td;
sigma_u = std(u1b(ks))
sigma_u_theorique = sqrt(covar(BF1('u', 'v'), sigv^2 * Te))   % bruit blanc de densite sigv^2 Te
sigma_y = std(y1b(ks))
figure
subplot(1, 2, 1), plot(t, y1b, t, y1), grid on, title('y'), legend('avec bruit', 'sans bruit')
subplot(1, 2, 2), plot(t, u1b, t, u1), grid on, title('u'), xlabel('t (s)')
exportgraphics(gcf, 'Q10.pdf', 'ContentType', 'vector');

%% ===================== Partie V : observateur augmente =====================
%% Q11. Synthese de l'observateur augmente
Wd   = (1/10e-3)^2                                   % (d_max/T_d)^2
La   = lqe(Aa, blkdiag(B,1), Ca, blkdiag(W,Wd), V)
eig(Aa - La*Ca)
ObsA = ss(Aa - La*Ca, [Ba La], eye(4), 0);   % COMPLETé : comme Obs, sur le modele augmente
xha  = lsim(ObsA, [-x*K', x*C'], t);
d_estime = xha(:, 4);
S11 = stepinfo(d_estime, t, dstep, 'SettlingTimeThreshold', 0.05);
temps_reponse_d = S11.SettlingTime
figure, plot(t, d_estime, t, dstep * ones(nt, 1), '--'), grid on, xlim([0 0.4])
legend('d estime', 'd'), xlabel('t (s)')
exportgraphics(gcf, 'Q11.pdf', 'ContentType', 'vector');

%% Q12. Compensation de la perturbation
Kd = (C*((A - B*K)\B)) \ (C*((A - B*K)\Bd))    % COMPLETé
Ka = [K Kd]

%% Q13. Boucle fermee et principe de separation
% Regulateur (question 14 de l'enonce) : entrees [r ; y_m], sortie u
% Régulateur
Ac2 = Aa - Ba*Ka - La*Ca;
Bc2 = [Ba*Kr, La];
Cc2 = -Ka;
Dc2 = [Kr 0]; % COMPLETé
% a) Matrices du rappel : etat [x ; xha], entrees [r ; d ; v], sorties [y ; u ; d estime]
Abf2 = [A, -B*Ka; La*C, Aa - Ba*Ka - La*Ca]; % COMPLETé
Bbf2 = [B*Kr, Bd, zeros(3,1); Ba*Kr, zeros(4,1), La];   % COMPLETé
Cbf2 = [C, zeros(1, 4); zeros(1, 3), -Ka; zeros(1, 6), 1];
Dbf2 = [0 0 0; Kr 0 0; 0 0 0];
BF2e = ss(Abf2, Bbf2, Cbf2, Dbf2);
eig(Abf2)                                            % 7 poles
%    Meme boucle fermee avec connect : le regulateur fournit aussi d estime
Reg2 = ss(Ac2, Bc2, [Cc2; 0 0 0 1], [Dc2; 0 0], ...
          'InputName', {'r', 'ym'}, 'OutputName', {'u', 'dh'});
BF2 = connect(Proc, Reg2, Mes, {'r', 'd', 'v'}, {'y', 'u', 'dh'});
pole(BF2)                                            % memes poles
% b) Coordonnees (x, erreur d'estimation)
Abf = [A - B*K, B*Ka; zeros(4,3), Aa - La*Ca]   % COMPLETé : matrice A_bf du rappel
eig(Abf)                                             % a comparer a eig(A-BK) et eig(Aa-La Ca)
% c) Matrices d'entree
B_r = B * Kr                                         % la consigne n'agit que sur x
Bd_moins_BKd = Bd - B*Kd                    % COMPLETé

%% Q14. Forme d'etat du regulateur
Ac2, Bc2, Cc2, Dc2
eig(Ac2)                                             % valeurs propres du regulateur
Ac2(:, end)                                          % derniere colonne

%% Q15. Simulation LQ + observateur augmente
s2e = lsim(BF2e, [r d zeros(nt, 1)], t);                                       % representation d'etat
s2  = lsim(BF2, [r d zeros(nt, 1)], t);   y2 = s2(:, 1);   u2 = s2(:, 2);   dh2 = s2(:, 3);
s2b = lsim(BF2, [r d v], t);              y2b = s2b(:, 1); u2b = s2b(:, 2);
ecart_entre_representations = max(abs(s2e(:) - s2(:)))                         % ~ 0
% a) Echelon de consigne, pic d'erreur sous d, valeur finale
S15 = stepinfo(y2(k1), t(k1), r0, 'SettlingTimeThreshold', 0.05)
max_u = max(abs(u2(k1)))
pic_erreur_d = max(abs(y2(~k1) - r0))
y_final = y2(end)
% b) Avec bruit
sigma_u = std(u2b(ks))
sigma_u_theorique = sqrt(covar(BF2('u', 'v'), sigv^2 * Te))
sigma_y = std(y2b(ks))
figure
subplot(2, 2, 1), plot(t, y2b, t, y2), grid on, title('y'), legend('avec bruit', 'sans bruit')
subplot(2, 2, 2), plot(t, u2b, t, u2), grid on, title('u')
subplot(2, 2, 3), plot(t, y1, t, y2), grid on, ylim([0.85 1.12]), title('y sans bruit')
legend('LQ + Kalman', 'LQ + obs. augmente'), xlabel('t (s)')
subplot(2, 2, 4), plot(t, d, '--', t, dh2), grid on, title('d et d estime'), xlabel('t (s)')
exportgraphics(gcf, 'Q15.pdf', 'ContentType', 'vector');

%% ===================== Partie VI : marges et amelioration du reglage =====================
%% Q16. Marges des trois commandes (umax = 2 V)
% % Boucle ouverte a l'entree du procede : L(p) = Ky(p) G(p), -Ky = transfert y_m -> u
% G     = ss(A, B, C, 0);
% L_LQ  = [];  % A COMPLETER : retour d'etat, K (pI - A)^-1 B (commande ss)
% L_FK  = [];  % A COMPLETER : -(transfert y_m -> u de Reg1) * G, avec Reg1('u', 'ym')
% L_AUG = [];  % A COMPLETER : idem avec Reg2
% marges_LQ  = allmargin(L_LQ)
% marges_FK  = allmargin(L_FK)
% marges_AUG = allmargin(L_AUG)
% 
%% Q17. Amelioration du reglage : on diminue umax (observateur augmente inchange)
% fprintf('\n umax   tr(ms)  D(%%)  max|u|  sigma_u   kmin   kmax  phase  retard(ms)\n')
% for umax_i = [2 1 0.5 0.35 0.25]
%     Ki   = [];   % A COMPLETER : gain LQ pour u_max = umax_i
%     Kri  = [];   % A COMPLETER : gain de precompensation
%     Kai  = [];   % A COMPLETER : [Ki, Kd correspondant]
%     Regi = ss([], [], [], [], 'InputName', {'r', 'ym'}, 'OutputName', 'u');   % A COMPLETER (question 14)
%     BFi  = connect(Proc, Regi, Mes, {'r', 'd', 'v'}, {'y', 'u'});
%     Si   = stepinfo(BFi('y', 'r'), 'SettlingTimeThreshold', 0.05);
%     ui   = step(BFi('u', 'r'), 0.5);
%     sui  = sqrt(covar(BFi('u', 'v'), sigv^2 * Te));
%     mi   = allmargin(-Regi('u', 'ym') * G);
%     GM   = mi.GainMargin;
%     fprintf('%5.2f  %6.0f  %5.1f  %6.2f  %7.2f  %6.3f  %5.2f  %5.1f  %8.2f\n', umax_i, 1e3*Si.SettlingTime, ...
%             Si.Overshoot, max(abs(ui)), sui, max(GM(GM < 1)), min(GM(GM > 1)), min(mi.PhaseMargin), 1e3*min(mi.DelayMargin));
% end
% % b) Plus grande valeur qui respecte tout le cahier des charges
% umaxF = []   % A COMPLETER : valeur retenue
% KF    = lqr(A, B, Q, 1/umaxF^2)
% KrF   = -1 / (C * ((A - B*KF) \ B))
% eig(A - B*KF)
% 
%% Q18. Simulation du regulateur final
% KaF  = [KF, (C * ((A - B*KF) \ B)) \ (C * ((A - B*KF) \ Bd))];
% Ac2F = Aa - Ba*KaF - La*Ca;   Bc2F = [Ba*KrF La];   Cc2F = -KaF;   Dc2F = [KrF 0];
% Reg2F = ss(Ac2F, Bc2F, [Cc2F; 0 0 0 1], [Dc2F; 0 0], ...
%            'InputName', {'r', 'ym'}, 'OutputName', {'u', 'dh'});
% BF2F = connect(Proc, Reg2F, Mes, {'r', 'd', 'v'}, {'y', 'u', 'dh'});
% sF  = lsim(BF2F, [r d zeros(nt, 1)], t);   yF  = sF(:, 1);   uF  = sF(:, 2);    % sans bruit
% sFb = lsim(BF2F, [r d v], t);              yFb = sFb(:, 1);  uFb = sFb(:, 2);   % avec bruit
% % a) Indicateurs
% SF = stepinfo(yF(k1), t(k1), r0, 'SettlingTimeThreshold', 0.05)
% max_u = max(abs(uF(k1)))
% pic_erreur_d = max(abs(yF(~k1) - r0))
% y_final = yF(end)
% sigma_u = std(uFb(ks))
% sigma_u_theorique = sqrt(covar(BF2F('u', 'v'), sigv^2 * Te))
% sigma_y = std(yFb(ks))
% % b) Marges du regulateur final
% marges_final = allmargin(-Reg2F('u', 'ym') * G)
% figure
% subplot(1, 2, 1), plot(t, y2b, t, yFb, t, yF), grid on, title('y'), xlabel('t (s)')
% legend('u_{max} = 2 V, bruit', 'u_{max} final, bruit', 'u_{max} final, sans bruit')
% subplot(1, 2, 2), plot(t, u2b, t, uFb), grid on, title('u (avec bruit)'), xlabel('t (s)')
% legend('u_{max} = 2 V', 'u_{max} final')
% 
%% ===================== Partie VII : modele non lineaire =====================
%% Q19. Modele non lineaire boucle par le regulateur final
% % Etat complet Z = [I ; z ; dz/dt ; etat du regulateur (4)]
% Urepos = 4;                                           % tension de repos (d = -1 V)
% tv = (0:Te:1.5)';                                     % instants du bruit
% rng(11),  vk = sigv * randn(size(tv));                % valeurs du bruit
% rnl = @(tt) -10*(tt >= 0.4) + 20*(tt >= 0.7) - 10*(tt >= 1);   % consigne (V) : +-2,5 mm
% vnl = @(tt) interp1(tv, vk, tt, 'previous');                    % bruit maintenu sur Te
% ym  = @(tt, Z) beta*Z(2) + vnl(tt);                             % mesure bruitee
% % A COMPLETER : remplacer les deux [] ci-dessous (regulateur final : Ac2F, Bc2F, Cc2F, Dc2F)
% U   = @(tt, Z) min(max(Urepos + [], 0), 15);         % tension appliquee, saturee entre 0 et 15 V
% F   = @(tt, Z) [f_nl(Z(1:3), U(tt, Z));               % procede non lineaire
%                 []];                                  % equation d'etat du regulateur final
% Z0  = [0.4; 0; 0; 0; 0; 0; 0];                        % I(0) = 0,4 A, bille au repos en z = 0
% opts = odeset('MaxStep', 1e-4);                       % pas < Te : aucune valeur du bruit n'est sautee
% [tq, Z] = ode45(F, 0:1e-4:1.4, Z0, opts);
% % Grandeurs a tracer
% y_nl = beta * Z(:, 2);
% dh_nl = Z(:, 7);
% U_nl = zeros(size(tq));
% for k = 1:length(tq)
%     U_nl(k) = U(tq(k), Z(k, :)');
% end
% figure
% subplot(3, 1, 1), plot(tq, y_nl, tq, rnl(tq), '--'), grid on, ylabel('y (V)'), legend('y', 'consigne')
% subplot(3, 1, 2), plot(tq, U_nl), grid on, ylabel('U (V)')
% subplot(3, 1, 3), plot(tq, dh_nl), grid on, ylabel('d estime (V)'), xlabel('t (s)')
% % Erreur moyenne et d estime en fin de chaque palier
% for fin = [0.4 0.7 1.0 1.4]
%     sel = tq > fin - 0.1 & tq < fin;
%     fprintf('palier finissant a %.1f s : erreur moyenne %.3f V, d estime %.2f V\n', ...
%             fin, mean(y_nl(sel) - rnl(tq(sel))), mean(dh_nl(sel)));
% end
% U_min_max = [min(U_nl) max(U_nl)]
% pourcentage_sature = 100 * mean(U_nl <= 0 | U_nl >= 15)
% % Controle : d estime doit converger vers -1 V au premier palier
% 
%% ===================== Bonus : autres points de fonctionnement =====================
%% Q20 (bonus). Test du regulateur final sur les modeles linearises en zeq = -2,5 mm et +2,5 mm
% % Les regulateurs (synthetises en zeq = 0) ne sont pas modifies : seul le procede change.
% Reg1F = ss(A - B*KF - L*C, [B*KrF L], -KF, [KrF 0], ...  % LQ + filtre de Kalman, meme reglage
%            'InputName', {'r', 'ym'}, 'OutputName', 'u');
% figure
% for zeq = [-2.5e-3, 2.5e-3]
%     % a) Modele linearise tangent en zeq
%     e   = ef - zeq;                                % entrefer a l'equilibre (m)
%     I0z = [];                                      % A COMPLETER
%     U0z = [];                                      % A COMPLETER
%     Az  = [];                                      % A COMPLETER : A(zeq)
%     fprintf('\nzeq = %+.1f mm : I0 = %.3f A, U0 = %.2f V, pole instable = %.1f rad/s\n', ...
%             1e3*zeq, I0z, U0z, sqrt(2*g/e));
%     Procz = ss(Az, [B Bd], C, 0, 'InputName', {'u', 'd'}, 'OutputName', 'y');
%     % b) Regulateur final, scenario sans bruit
%     BFz = connect(Procz, Reg2F, Mes, {'r', 'd', 'v'}, {'y', 'u', 'dh'});
%     sz  = lsim(BFz, [r d zeros(nt, 1)], t);
%     Sz  = stepinfo(sz(k1, 1), t(k1), r0, 'SettlingTimeThreshold', 0.05);
%     fprintf('regulateur final : tr = %.0f ms, D = %.1f %%, max|u| = %.2f V, pic sous d = %.3f V, y final = %.4f\n', ...
%             1e3*Sz.SettlingTime, Sz.Overshoot, max(abs(sz(k1, 2))), max(abs(sz(~k1, 1) - r0)), sz(end, 1));
%     % c) Marges (allmargin) et sigma_u (covar), reglage final puis reglage initial umax = 2 V
%     Gz = ss(Az, B, C, 0);
%     mF = allmargin(-Reg2F('u', 'ym') * Gz);
%     mI = allmargin(-Reg2('u', 'ym') * Gz);
%     fprintf('final   : k dans ]%.3f ; %.2f[, phase %.1f deg, retard %.2f ms, sigma_u = %.2f V\n', ...
%             max(mF.GainMargin(mF.GainMargin < 1)), min(mF.GainMargin(mF.GainMargin > 1)), ...
%             min(mF.PhaseMargin), 1e3*min(mF.DelayMargin), sqrt(covar(BFz('u', 'v'), sigv^2 * Te)));
%     BFIz = connect(Procz, Reg2, Mes, {'r', 'd', 'v'}, {'y', 'u', 'dh'});
%     fprintf('initial : k dans ]%.3f ; %.2f[, retard %.2f ms, sigma_u = %.2f V\n', ...
%             max(mI.GainMargin(mI.GainMargin < 1)), min(mI.GainMargin(mI.GainMargin > 1)), ...
%             1e3*min(mI.DelayMargin), sqrt(covar(BFIz('u', 'v'), sigv^2 * Te)));
%     % d) LQ + filtre de Kalman de meme reglage, meme scenario
%     BF1z = connect(Procz, Reg1F, Mes, {'r', 'd', 'v'}, {'y', 'u'});
%     s1z  = lsim(BF1z, [r d zeros(nt, 1)], t);
%     fprintf('LQ + filtre de Kalman : y(td) = %.3f, y final = %.3f\n', s1z(find(k1, 1, 'last'), 1), s1z(end, 1));
%     subplot(1, 2, 1), plot(t, sz(:, 1)), hold on
%     subplot(1, 2, 2), plot(t, sz(:, 2)), hold on
% end
% subplot(1, 2, 1), plot(t, yF, 'k--'), grid on, title('y (regulateur final)'), xlabel('t (s)')
% legend('z_{eq} = -2,5 mm', 'z_{eq} = +2,5 mm', 'z_{eq} = 0')
% subplot(1, 2, 2), grid on, title('u'), xlabel('t (s)')
