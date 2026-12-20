%% script_TP_chydr.m -- TP Pilotage d'une centrale hydroelectrique (UE C2, AMoRob)
% Genere toutes les figures du rapport dans le dossier ./figures (format .png)
% A lancer depuis le dossier du TP (datahydr.mat, ppcom.m, ppfil.m, bezout.m, Trace_Mm.m)
clear, close all
if ~exist('figures','dir'), mkdir figures, end
sv = @(name) saveas(gcf, fullfile('figures',[name '.png']));

load datahydr.mat            % G, K, R, S, T, C, F, Ta, Tw, TI, kw  (fichier "datachydr.mat" de l'enonce)
s  = tf('s');
G1 = 1/(1+TI*s);
G2 = (1 - Tw*s + kw*s^2)/(1 + Tw/2*s + kw*s^2);
G3 = 1/(Ta*s);
G  = minreal(G1*G2*G3);

%% II. Boucle ouverte
zpk(G), zero(G), pole(G), damp(G)
figure, step(G, 10), grid on, title('Reponse indicielle de G'), sv('II2_step_G')
figure, bode(G, G2), grid on, legend('G','G_2'), sv('II4_bode_G')
% II.3 : ouvrir chydr_s.mdl, lancer la simulation (scenario du fichier) puis exporter le scope -> figures/II3_chydr_s.png

%% III. Boucle fermee avec le regulateur fourni (K = R/S)
K  = tf(R, S);  order(K)
L  = K*G;
Syd = feedback(1, L);      % y/d   (d perturbation de sortie)
Tyd = feedback(L, 1);      % 1 - Syd
Sub = feedback(K, G);      % u/b   (au signe pres)
pole(Syd)                  % 9 poles, tous a partie reelle < 0
roots(conv(C,F))           % poles "prevus" par la synthese (modele avec kw = 1/3)
% rejet d'un echelon de charge (1 %)
figure, step(-G3*Syd, Tyd, 40), grid on, legend('y / w_{ch} (Hz)','w_M / w_{ch}')
title('Echelon de charge'), sv('III2_charge')
figure, bodemag(Syd, Tyd, Sub), grid on, legend('S_{yd}','1-S_{yd}','S_{ub}'), sv('III3_bode_sensib')
figure, bode(L), grid on, title('Bode de L'), sv('III4_bode_L')
figure, Trace_Mm(L), axis([-3 1 -2 2]), sv('III4_nyquist_L')
allmargin(L), Mm = 1/norm(Syd, inf)
% III.5 : simuler chydrbf_s.mdl et chydrbf_bruite_s.mdl -> figures/III5_chydrbf.png, III5_bruit.png
% Sensibilite parametrique (+/-10 %)
Tau = ureal('Ta',Ta,'Percentage',10); Twu = ureal('Tw',Tw,'Percentage',10);
TIu = ureal('TI',TI,'Percentage',10); kwu = ureal('kw',kw,'Percentage',10);
Gu  = 1/(1+TIu*s) * (1 - Twu*s + kwu*s^2)/(1 + Twu/2*s + kwu*s^2) * 1/(Tau*s);
figure, step(usample(feedback(Gu*K,1),30), 40), grid on, title('Faisceau +/-10 %'), sv('III5_param')

%% IV. Synthese RST par placement de poles robuste
Tc = 0.6; Tf = 2;
B  = [kw -Tw 1];
A  = conv(conv([Ta 0],[TI 1]),[kw Tw/2 1]);
C2 = ppcom(B, A, Tc);                 % polynome de commande (4 racines)
Aa = conv(A, [1 0]);                  % modele augmente A*p (action integrale)
F2 = ppfil(B, Aa, Tf);                % polynome de filtrage (5 racines)
roots(C2), roots(F2)
[Sl, R2] = bezout(B, Aa, conv(C2,F2));
S2 = conv(Sl, [1 0]);
T2 = polyval(C2,0)/polyval(B,0)*F2;
k  = 1/S2(1); S2 = k*S2; R2 = k*R2; T2 = k*T2;   % normalisation S unitaire (necessaire fig. 3)
K2 = tf(R2,S2); L2 = K2*G;
allmargin(L2), Mm2 = 1/norm(feedback(1,L2), inf)
figure, Trace_Mm(L2), axis([-3 1 -2 2]), sv('IV3_nyquist_L2')
Abf2 = conv(A,S2) + [zeros(1,length(conv(A,S2))-length(conv(B,R2))) conv(B,R2)];
figure, step(tf(conv(B,T2),Abf2), -G3*feedback(1,L2), 40), grid on
legend('consigne (echelon 1 Hz)','charge (echelon 1 %)'), sv('IV3_reponses')
% IV.5-6 : schema fig. 3 sous Simulink avec T2/F2, R2/F2, (F2-S2)/F2 et saturation [0, 100]
%          -> figures/IV5_demarrage.png ; version fig. 2 (1/S2 puis saturation) -> figures/IV6_windup.png
% IV.7 : sensibilite a Ta
figure, hold on
for a = [0.7 0.9 1 1.1 1.3]
    Ga = minreal(G1*G2/(a*Ta*s)); step(-1/(a*Ta*s)*feedback(1,K2*Ga), 40)
end
grid on, legend('0.7 T_a','0.9 T_a','T_a','1.1 T_a','1.3 T_a'), title('Rejet de charge, T_a incertain'), sv('IV7_Ta')
% IV.8 : influence de Tc et Tf
for Tc_ = [0.6 1], for Tf_ = [2 3 4]
    Cx = ppcom(B,A,Tc_); Fx = ppfil(B,Aa,Tf_); [Sx,Rx] = bezout(B,Aa,conv(Cx,Fx)); Sx = conv(Sx,[1 0]);
    Lx = tf(Rx,Sx)*G; fprintf('Tc=%.1f Tf=%.1f  Mm=%.3f\n', Tc_, Tf_, 1/norm(feedback(1,Lx),inf));
end, end
