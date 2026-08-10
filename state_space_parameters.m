%%
clc
clear
close all

% Parâmetros nominais (Motor industrial pequeno)
Pn = 3000;      % 4 HP
Vn = 380;       % Tensão nominal (RMS linha-linha)
f = 50;         % 50 Hz
P = 2;          % pares de Polos

% Parâmetros do modelo 
% Resistências
Rs = 2.3;       % ohm
Rr = 1.55;      % ohm

% Indutâncias
Lm  = 0.245;    % H
Ls  = 0.261;    % H
Lr  = 0.261;    % H
Lls = Ls - Lm;  % 0.016 H
Llr = Lr - Lm;  % 0.016 H

% Mecânicos
J = 0.03;       % kg.m^2
B = 0.002;      % N.m.s/rad
Bf = B;    % atrito viscoso
 %Constantes auxiliares para o Espaço de Estados
sigma = 1 - (Lm^2)/(Ls*Lr);
Tr = Lr/Rr;     % Constante de tempo do rotor

% Cálculo da velocidade síncrona (ômega e)
we = 2 * pi * f;

% Organizando os parâmetros para o bloco
params.Rs = Rs; params.Rr = Rr;
params.Ls = Ls; params.Lr = Lr; params.Lm = Lm;
params.P  = P;  params.J  = J;  params.B  = B;
params.we = we;

%% Ponto de operação ATUALIZADO
psi_ds0 =  0.0397;
psi_qs0 = -0.9328;
psi_dr0 = -0.2050;
psi_qr0 = -0.8146;
wm0     = 149.65;

ids0 =  7.485;
iqs0 = -5.419;

vd0 = 310;
vq0 = 0;

TL0 = 20;

x0 = [psi_ds0;
      psi_qs0;
      psi_dr0;
      psi_qr0;
      wm0];

u0 = [vd0;
      vq0];

y0 = [ids0;
      iqs0];

%% Constantes auxiliares
Delta = Ls*Lr - Lm^2;

a1 = Rs*Lr/Delta;
a2 = Rs*Lm/Delta;
a3 = Rr*Lm/Delta;
a4 = Rr*Ls/Delta;
kt = (3/2)*P*(Lm/Delta);

wr0 = P*wm0;

%% Matrizes do modelo linear
A = [ -a1,          we,          a2,                0,                 0;
      -we,         -a1,           0,               a2,                 0;
       a3,           0,         -a4,         we - wr0,         -P*psi_qr0;
        0,          a3,     -(we - wr0),          -a4,          P*psi_dr0;
   -(kt/J)*psi_qr0, (kt/J)*psi_dr0, (kt/J)*psi_qs0, -(kt/J)*psi_ds0,   -Bf/J ];

B = [1 0;
     0 1;
     0 0;
     0 0;
     0 0];

C = [ Lr/Delta,   0,     -Lm/Delta,   0,   0;
        0,      Lr/Delta,   0,      -Lm/Delta, 0 ];

D = zeros(2,2);
%%
%% Validação da linearização com degrau em v_d em t = 1.7 s

sys = ss(A,B,C,D);

t = 0:1e-4:2.0;

Delta_vd = 5;   % mesmo valor usado no Simulink

u = zeros(length(t),2);
u(t >= 1.7, 1) = Delta_vd;   % degrau no canal de v_d

[y_lin, t_lin] = lsim(sys, u, t);

% saídas incrementais
Delta_ids_lin = y_lin(:,1);
Delta_iqs_lin = y_lin(:,2);

% saídas absolutas
ids_lin = ids0 + Delta_ids_lin;
iqs_lin = iqs0 + Delta_iqs_lin;

% janela de visualização: um pouco antes e depois do degrau
t_ini = 1.695;
t_fim = 1.760;

idx = (t_lin >= t_ini) & (t_lin <= t_fim);

figure

subplot(2,1,1)
plot(t_lin(idx), ids_lin(idx), 'LineWidth', 1.8)
grid on
ylabel('i_{ds} (A)')
title('Resposta linear das correntes ao degrau em v_d')
xlim([t_ini t_fim])

subplot(2,1,2)
plot(t_lin(idx), iqs_lin(idx), 'LineWidth', 1.8)
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
xlim([t_ini t_fim])
%% Sistema em espaço de estados
sys = ss(A,B,C,D);

%% Mostrar matrizes
disp('Matriz A =')
disp(A)

disp('Matriz B =')
disp(B)

disp('Matriz C =')
disp(C)

disp('Matriz D =')
disp(D)

%% Polos do sistema
disp('Polos da planta linear:')
disp(eig(A))

%% Controlabilidade
Co = ctrb(A,B);
rank_Co = rank(Co);
disp(['Posto da matriz de controlabilidade = ', num2str(rank_Co)])

%% Observabilidade
Ob = obsv(A,C);
rank_Ob = rank(Ob);
disp(['Posto da matriz de observabilidade = ', num2str(rank_Ob)])

%% Funções de transferência MIMO
G = tf(sys);
disp('Matriz de funções de transferência G(s) =')
G;

%% =========================
%% STEP PADRONIZADO - PLANTA
%% =========================

t = 0:0.0005:0.25;  % tempo padrão

[y,t] = step(sys, t);

figure

subplot(2,1,1)
plot(t, y(:,:,1), 'LineWidth',1.5)
grid on
title('Resposta ao degrau - saída i_{ds}')
xlabel('Tempo (s)')
ylabel('Corrente (A)')
legend('v_d → i_{ds}', 'v_q → i_{ds}', 'Location','best')

subplot(2,1,2)
plot(t, y(:,:,2), 'LineWidth',1.5)
grid on
title('Resposta ao degrau - saída i_{qs}')
xlabel('Tempo (s)')
ylabel('Corrente (A)')
legend('v_d → i_{qs}', 'v_q → i_{qs}', 'Location','best')

sgtitle('Resposta ao degrau da planta linear MIMO')

%% =========================
%% RESPOSTA COM CONDIÇÃO INICIAL (PADRÃO)
%% =========================

t = 0:0.0005:0.25;

[y,t,x] = initial(sys, x0, t);

figure

subplot(2,1,1)
plot(t, y(:,1), 'LineWidth',1.5)
grid on
title('Resposta com condição inicial - i_{ds}')
xlabel('Tempo (s)')
ylabel('Corrente (A)')
yline(0,'k--')

subplot(2,1,2)
plot(t, y(:,2), 'LineWidth',1.5)
grid on
title('Resposta com condição inicial - i_{qs}')
xlabel('Tempo (s)')
ylabel('Corrente (A)')
yline(0,'k--')

sgtitle('Resposta da planta linear para condição inicial')
%% Ganho DC, se existir
try
    Kdc = dcgain(sys);
    disp('Ganho DC da planta:')
    disp(Kdc)
catch
    disp('Não foi possível calcular o ganho DC diretamente.')
end

%% =========================================================
%% PARAMETROS GERAIS DOS GRAFICOS
%% =========================================================

t_ctrl = 0:5e-4:0.30;


%% =========================================================
%% 1) REALIMENTACAO DE ESTADOS - ALOCACAO DE POLOS
%% =========================================================
% Este método utiliza a alocação direta de polos para definir 
% a dinâmica da malha fechada.
% Este método utiliza a alocação direta de polos para
% definir a dinâmica da malha fechada.
% Polos mais distantes da origem (valores mais negativos) 
% resultam em uma resposta 
% mais rápida, porém com maior esforço de controle (tensão).

P_desejados = [-80 -90 -100 -110 -120];

% Cálculo da matriz de ganho K (vetor de retroação de estados)
% A função 'place' resolve o problema de alocação de polos, garantindo que os
% autovalores da matriz (A - B*K) sejam exatamente os definidos em P_desejados
K_pp = place(A,B,P_desejados);

% Definição da dinâmica da planta em malha fechada (Acl = A - B*K)
% Esta matriz representa o sistema sob a ação do controlador projetado.
Acl_pp = A - B*K_pp;
% Criação do objeto de sistema no Espaço de Estados (State-Space) 
% para simulação
sys_pp = ss(Acl_pp,B,C,D);

disp('Ganho por alocacao de polos K_pp =')
disp(K_pp)
% Verificação: cálculo dos autovalores da malha fechada
% Deve confirmar que os polos obtidos coincidem com os polos desejados.
disp('Autovalores de A-BK_pp =')
disp(eig(Acl_pp))


%% Resposta ao degrau - Alocacao de polos
[y_pp,t] = step(sys_pp,t_ctrl);

figure
subplot(2,1,1)
plot(t,squeeze(y_pp(:,1,1)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_pp(:,1,2)),'LineWidth',1.5)
grid on
ylabel('i_{ds} (A)')
title('Alocação de polos - resposta ao degrau em i_{ds}')
legend('v_d \rightarrow i_{ds}','v_q \rightarrow i_{ds}','Location','best')

subplot(2,1,2)
plot(t,squeeze(y_pp(:,2,1)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_pp(:,2,2)),'LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Alocação de polos - resposta ao degrau em i_{qs}')
legend('v_d \rightarrow i_{qs}','v_q \rightarrow i_{qs}','Location','best')

sgtitle('Resposta ao degrau - controlador por alocação de polos')
exportgraphics(gcf,'pole_step.png','Resolution',300)


%% Resposta com condicao inicial - Alocacao de polos
[y0_pp,t] = initial(sys_pp,x0,t_ctrl);

figure
subplot(2,1,1)
plot(t,y0_pp(:,1),'LineWidth',1.5)
grid on
ylabel('i_{ds} (A)')
title('Alocação de polos - resposta com condição inicial em i_{ds}')
yline(0,'k--')

subplot(2,1,2)
plot(t,y0_pp(:,2),'LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Alocação de polos - resposta com condição inicial em i_{qs}')
yline(0,'k--')

sgtitle('Resposta com condição inicial - alocação de polos')
exportgraphics(gcf,'pole_initial.png','Resolution',300)


%% =========================================================
%% 2) CONTROLADOR LQR - TEMPO CONTINUO
% A sintonia de Q e R é o "coração" do controle ótimo.
% Q: Pesa a importância de cada estado (erro). 
% Aumentar Q torna o controlador mais rápido e preciso.
% R: Pesa a importância do esforço de controle (tensão). 
% Aumentar R economiza a tensão do inversor, mas deixa 
% a resposta mais lenta.

%Q_lqr = diag([5e5 5e5 5e4 5e4 5e2]);
%R_lqr = diag([1e-2 1e-2]);

Q_lqr = diag([1e3 1e3 1e2 1e2 10]); % tolera mais erro
R_lqr = diag([1 1]); % tensão é "cara" e deve ser economizada

% Cálculo do ganho K pelo método LQR (Linear Quadratic Regulator)
% Minimiza o custo J = integral(x'Qx + u'Ru) dt
K_lqr = lqr(A,B,Q_lqr,R_lqr);
% Dinâmica da malha fechada (Acl = A - B*K)
Acl_lqr = A - B*K_lqr;
sys_lqr = ss(Acl_lqr,B,C,D);

disp('Ganho LQR K_lqr =')
disp(K_lqr)
disp('Autovalores de A-BK_lqr =')
disp(eig(Acl_lqr)) % Garantir que todos estejam no semiplano esquerdo (estabilidade)


%% Resposta ao degrau - LQR
[y_lqr,t] = step(sys_lqr,t_ctrl);

figure
subplot(2,1,1)
plot(t,squeeze(y_lqr(:,1,1)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_lqr(:,1,2)),'LineWidth',1.5)
grid on
ylabel('i_{ds} (A)')
title('LQR - resposta ao degrau em i_{ds}')
legend('v_d \rightarrow i_{ds}','v_q \rightarrow i_{ds}','Location','best')

subplot(2,1,2)
plot(t,squeeze(y_lqr(:,2,1)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_lqr(:,2,2)),'LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('LQR - resposta ao degrau em i_{qs}')
legend('v_d \rightarrow i_{qs}','v_q \rightarrow i_{qs}','Location','best')

sgtitle('Resposta ao degrau - controlador LQR')
exportgraphics(gcf,'lqr_step.png','Resolution',300)


%% Resposta com condicao inicial - LQR
[y0_lqr,t] = initial(sys_lqr,x0,t_ctrl);

figure
subplot(2,1,1)
plot(t,y0_lqr(:,1),'LineWidth',1.5)
grid on
ylabel('i_{ds} (A)')
title('LQR - resposta com condição inicial em i_{ds}')
yline(0,'k--')

subplot(2,1,2)
plot(t,y0_lqr(:,2),'LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('LQR - resposta com condição inicial em i_{qs}')
yline(0,'k--')

sgtitle('Resposta com condição inicial - LQR')
exportgraphics(gcf,'lqr_initial.png','Resolution',300)
%%
%% =========================================================
%% 2.1) COMPENSACAO DE ERRO EM REGIME PERMANENTE - LQR
% A compensação de ganho prévio (Kr) garante que o valor 
% final seja igual à referência (erro zero).
% Cálculo do ganho DC (Steady-State Gain)
% da malha fechada
Gdc_lqr = -C*inv(A-B*K_lqr)*B;

disp('Ganho DC da malha fechada:')
disp(Gdc_lqr)

Kr_lqr = inv(Gdc_lqr); % Kr ajusta o ganho da malha para 
% corrigir o erro em regime permanente

disp('Ganho de referencia Kr_lqr =')
disp(Kr_lqr)

% Sistema compensado: Entrada agora é multiplicada por Kr
sys_lqr_comp = ss(A-B*K_lqr, B*Kr_lqr, C, D);

%% Resposta ao degrau com compensacao
[y_lqr_comp,t] = step(sys_lqr_comp,t_ctrl);

figure

subplot(2,1,1)
plot(t,squeeze(y_lqr_comp(:,1,1)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_lqr_comp(:,1,2)),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
ylabel('i_{ds} (A)')
title('LQR compensado - resposta em i_{ds}')
legend('r_{ds} \rightarrow i_{ds}', ...
       'r_{qs} \rightarrow i_{ds}', ...
       'Location','best')

subplot(2,1,2)
plot(t,squeeze(y_lqr_comp(:,2,1)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_lqr_comp(:,2,2)),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('LQR compensado - resposta em i_{qs}')
legend('r_{ds} \rightarrow i_{qs}', ...
       'r_{qs} \rightarrow i_{qs}', ...
       'Location','best')

sgtitle('Resposta ao degrau - controlador LQR com compensação')

exportgraphics(gcf,'lqr_compensado.png','Resolution',300)


%% =========================================================
%% 5) CONTROLADOR DISCRETO - LQR COM COMPENSACAO Kr
%% =========================================================

Ts = 1e-3;              % Período de amostragem de 1ms (frequência de chaveamento)
t_disc = 0:Ts:0.30;

%% Discretizacao da planta
sys_d = c2d(sys, Ts, 'zoh'); %discretiza sys(A,B,C,D)

Gd = sys_d.A;
Hd = sys_d.B;
Cd = sys_d.C;
Dd = sys_d.D;

disp('Matriz G discreta =')
disp(Gd)

disp('Matriz H discreta =')
disp(Hd)

%% Controlabilidade discreta
Co_d = ctrb(Gd,Hd);
rank_Co_d = rank(Co_d);

disp('Posto da controlabilidade discreta =')
disp(rank_Co_d)

%% Projeto DLQR (Discreto)
% Similar ao LQR, mas projetado para minimizar 
% o custo em tempo discreto
Qd = Q_lqr;
Rd = R_lqr;

K_d = dlqr(Gd,Hd,Qd,Rd); %GANHO DISCRETO LQR

disp('Ganho discreto K_d =')
disp(K_d)

Gcl_d = Gd - Hd*K_d;

disp('Autovalores discretos de malha fechada =')
disp(eig(Gcl_d))

%% Sistema discreto em malha fechada sem compensacao
sys_d_cl = ss(Gcl_d,Hd,Cd,Dd,Ts);

%% Compensacao de referencia discreta Kr_d
Gdc_d = dcgain(sys_d_cl);

disp('Ganho DC discreto sem compensacao =')
disp(Gdc_d)

Kr_d = inv(Gdc_d);

disp('Ganho de referencia discreto Kr_d =')
disp(Kr_d)

%% Sistema discreto compensado
sys_d_ref = ss(Gcl_d, Hd*Kr_d, Cd, Dd, Ts);

%% Resposta ao degrau - discreto compensado
[y_d_ref,t_disc] = step(sys_d_ref,t_disc);

figure

subplot(2,1,1)
stairs(t_disc,squeeze(y_d_ref(:,1,1)),'LineWidth',1.5)
hold on
stairs(t_disc,squeeze(y_d_ref(:,1,2)),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
ylabel('i_{ds} (A)')
title('Resposta em i_{ds}')
legend('r_{ds} \rightarrow i_{ds}','r_{qs} \rightarrow i_{ds}','Location','best')

subplot(2,1,2)
stairs(t_disc,squeeze(y_d_ref(:,2,1)),'LineWidth',1.5)
hold on
stairs(t_disc,squeeze(y_d_ref(:,2,2)),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Resposta em i_{qs}')
legend('r_{ds} \rightarrow i_{qs}','r_{qs} \rightarrow i_{qs}','Location','best')

sgtitle('Resposta ao degrau - controlador LQR discreto com compensação K_r')

exportgraphics(gcf,'discreto_step.png','Resolution',300)


%% Resposta com condição inicial - discreto
[y0_d,t_disc] = initial(sys_d_cl,x0,t_disc);

figure

subplot(2,1,1)
stairs(t_disc,y0_d(:,1),'LineWidth',1.5)
yline(0,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
ylabel('i_{ds} (A)')
title('Resposta em i_{ds}')

subplot(2,1,2)
stairs(t_disc,y0_d(:,2),'LineWidth',1.5)
yline(0,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Resposta em i_{qs}')

sgtitle('Resposta com condição inicial - controlador LQR discreto')

exportgraphics(gcf,'discreto_initial.png','Resolution',300)


%% Comparação contínuo x discreto
% usa sys_lqr_ref ou sys_lqr_comp, dependendo do nome que tu deixou antes.
% Se teu sistema continuo compensado se chama sys_lqr_comp, usa ele:

[y_lqr_comp,t_cont] = step(sys_lqr_comp,t_ctrl);

figure

subplot(2,1,1)
plot(t_cont,squeeze(y_lqr_comp(:,1,1)),'LineWidth',1.5)
hold on
stairs(t_disc,squeeze(y_d_ref(:,1,1)),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
ylabel('i_{ds} (A)')
title('Comparação em i_{ds}')
legend('LQR contínuo + K_r','LQR discreto + K_{r,d}','Location','best')

subplot(2,1,2)
plot(t_cont,squeeze(y_lqr_comp(:,2,2)),'LineWidth',1.5)
hold on
stairs(t_disc,squeeze(y_d_ref(:,2,2)),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Comparação em i_{qs}')
legend('LQR contínuo + K_r','LQR discreto + K_{r,d}','Location','best')

sgtitle('Comparação entre controlador LQR contínuo e discreto com compensação de referência')

exportgraphics(gcf,'comparacao_continuo_discreto.png','Resolution',300)
%%
%% =========================================================
%% 2.2) LQR COM PRÉ-FILTRO DINÂMICO (PARA REDUZIR OVERSHOOT)
%% =========================================================
% Adiciona um filtro passa-baixas na referência para suavizar 
% a transição e evitar overshoot excessivo
% tau_filtro define a largura de banda (corte) do filtro
% Um valor de 0.01s a 0.02s costuma ser suficiente para máquinas de indução
tau_filtro = 0.015; 
Filtro = tf(1, [tau_filtro 1]);

% 2. Criar o sistema LQR com compensação de erro (Kr)
% Usamos o sys_lqr_comp
Kr_lqr = inv(dcgain(ss(A-B*K_lqr, B, C, D))); 
sys_lqr_comp = ss(A-B*K_lqr, B*Kr_lqr, C, D);

% 3. Aplicar o filtro na referência
% O operador '*' no MATLAB entre sistemas cria a cascata (Filtro -> Sistema)
sys_lqr_suave = sys_lqr_comp * Filtro;

% 4. Simular a resposta ao degrau
[y_suave, t_suave] = step(sys_lqr_suave, t_ctrl);

% 5. Plotar para comparação
figure
subplot(2,1,1)
plot(t_suave, squeeze(y_suave(:,1,1)), 'LineWidth', 2, 'Color', [0 0.4470 0.7410])
grid on
ylabel('i_{ds} (A)')
title('LQR com Filtro Dinâmico: Resposta em i_{ds}')
yline(1, 'k--')

subplot(2,1,2)
plot(t_suave, squeeze(y_suave(:,2,2)), 'LineWidth', 2, 'Color', [0.8500 0.3250 0.0980])
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('LQR com Filtro Dinâmico: Resposta em i_{qs}')
yline(1, 'k--')

sgtitle('Validação do Requisito de Overshoot (< 10%)')

%%
%% =========================================================
%% ENTREGA 3 - PROJETO DO OBSERVADOR (FILTRO DE KALMAN)
% Este script projeta um observador de estados de ordem plena para o modelo 
% linearizado da máquina de indução no referencial síncrono dq.

clear; clc;

%% 1) Verificação da observabilidade (Tempo Contínuo)
% O sistema é observável se o posto (rank) da matriz de observabilidade for igual ao número de estados.
Ob_c = obsv(A, C); 
rank_Ob_c = rank(Ob_c);

disp('================ ENTREGA 3 ================')
disp(['Posto da matriz de observabilidade contínua: ', num2str(rank_Ob_c)])

if rank_Ob_c == size(A, 1)
    disp('Status: O sistema é completamente observável.')
else
    error('O sistema NÃO é observável. Verifique a matriz C.');
end

%% 2) Discretização da planta (Tempo Discreto - ZOH)
% Conversão do modelo para tempo discreto utilizando o período de amostragem Ts.
Ts_obs = 1e-3; 
sys_obs_d = c2d(ss(A, B, C, D), Ts_obs, 'zoh'); 

Ad = sys_obs_d.A;
Bd = sys_obs_d.B;
Cd = sys_obs_d.C;

%% 3) Projeto do Filtro de Kalman Discreto
% O Filtro de Kalman minimiza o erro quadrático médio de estimação.
% G_noise: Matriz que define como o ruído de processo atua nos estados.
G_noise = eye(size(A, 1)); 

% Rn: Covariância do ruído de medição (confiança nos sensores de corrente).
% Qn: Covariância do ruído de processo (confiança no modelo matemático).
sigma_i = 0.05; 
Rn = diag([sigma_i^2, sigma_i^2]); 
Qn = diag([1e-7, 1e-7, 1e-7, 1e-7, 1e-4]); 

% Cálculo do ganho de Kalman (Lobs) em regime permanente via dlqe.
[Lobs, ~, ~] = dlqe(Ad, G_noise, Cd, Qn, Rn);

% Exibição dos resultados para validação
disp('Ganho do estimador (Lobs) calculado:')
disp(Lobs)
disp('Polos do estimador discreto (devem estar dentro do círculo unitário):')
disp(eig(Ad - Lobs * Cd))

%% Observação de uso no Simulink
% Este observador opera sobre o modelo INCREMENTAL (delta).
% As entradas (u_delta) e saídas (y_delta) devem ser subtraídas dos seus valores nominais de regime.

%% 5) Simulação do estimador com condição inicial diferente da planta
% Teste de convergência com condições iniciais diferentes (Planta vs. Estimador).
% Isso valida se o observador consegue "aprender" o estado real partindo de zero.
Tfinal_obs = 0.30;
t_obs = 0:Ts_obs:Tfinal_obs;
N = length(t_obs);

% Entrada incremental aplicada na planta linearizada
% Exemplo: degrau pequeno em vd em t = 0.05 s
u_obs = zeros(nu,N);
u_obs(1,t_obs >= 0.05) = 5;   % degrau de +5 V em vd
u_obs(2,t_obs >= 0.15) = 2;   % degrau de +2 V em vq

% Condição inicial da planta diferente da condição inicial do estimador
% Como o modelo é incremental, isto representa desvio em torno do ponto de operação.
x_delta0_planta = [0.05; -0.08; 0.03; -0.04; 2.0];
x_delta0_estim  = [0; 0; 0; 0; 0];

x_real = zeros(n,N);
x_hat  = zeros(n,N);
y_med  = zeros(ny,N);
y_hat  = zeros(ny,N);
erro_x = zeros(n,N);

x_real(:,1) = x_delta0_planta;
x_hat(:,1)  = x_delta0_estim;

rng(1)  % deixa o ruído repetível

for k = 1:N-1
    % Saída real medida com ruído gaussiano
    y_sem_ruido = Cd*x_real(:,k) + Dd*u_obs(:,k);
    ruido_med = sigma_i*randn(ny,1);
    y_med(:,k) = y_sem_ruido + ruido_med;

    % Saída estimada
    y_hat(:,k) = Cd*x_hat(:,k) + Dd*u_obs(:,k);

    % Atualização do estimador de Kalman em forma de observador discreto
    % xhat[k+1] = Ad*xhat[k] + Bd*u[k] + Lobs*(y[k] - yhat[k])
    x_hat(:,k+1) = Ad*x_hat(:,k) + Bd*u_obs(:,k) + Lobs*(y_med(:,k) - y_hat(:,k));

    % Atualização da planta linear discreta
    x_real(:,k+1) = Ad*x_real(:,k) + Bd*u_obs(:,k);
end

% Último ponto de saída
yst = Cd*x_real(:,N) + Dd*u_obs(:,N);
y_med(:,N) = yst + sigma_i*randn(ny,1);
y_hat(:,N) = Cd*x_hat(:,N) + Dd*u_obs(:,N);
erro_x = x_real - x_hat;

%% 6) Gráficos: estados reais x estados estimados
figure
subplot(3,2,1)
stairs(t_obs,x_real(1,:),'LineWidth',1.4); hold on
stairs(t_obs,x_hat(1,:),'--','LineWidth',1.4); grid on
ylabel('\Delta\psi_{ds}')
legend('Real','Estimado','Location','best')

subplot(3,2,2)
stairs(t_obs,x_real(2,:),'LineWidth',1.4); hold on
stairs(t_obs,x_hat(2,:),'--','LineWidth',1.4); grid on
ylabel('\Delta\psi_{qs}')
legend('Real','Estimado','Location','best')

subplot(3,2,3)
stairs(t_obs,x_real(3,:),'LineWidth',1.4); hold on
stairs(t_obs,x_hat(3,:),'--','LineWidth',1.4); grid on
ylabel('\Delta\psi_{dr}')
legend('Real','Estimado','Location','best')

subplot(3,2,4)
stairs(t_obs,x_real(4,:),'LineWidth',1.4); hold on
stairs(t_obs,x_hat(4,:),'--','LineWidth',1.4); grid on
ylabel('\Delta\psi_{qr}')
legend('Real','Estimado','Location','best')

subplot(3,2,5)
stairs(t_obs,x_real(5,:),'LineWidth',1.4); hold on
stairs(t_obs,x_hat(5,:),'--','LineWidth',1.4); grid on
ylabel('\Delta\omega_m')
xlabel('Tempo [s]')
legend('Real','Estimado','Location','best')

sgtitle('Filtro de Kalman: estados reais e estimados')
exportgraphics(gcf,'entrega3_estados_estimados.png','Resolution',300)

%% 7) Gráficos: erro de estimação
figure
stairs(t_obs,erro_x','LineWidth',1.3)
grid on
xlabel('Tempo [s]')
ylabel('Erro de estimação')
title('Erro x - xhat')
legend('\psi_{ds}','\psi_{qs}','\psi_{dr}','\psi_{qr}','\omega_m','Location','best')
exportgraphics(gcf,'entrega3_erro_estimacao.png','Resolution',300)

%% 8) Gráficos: medidas com ruído e saída estimada
figure
subplot(2,1,1)
stairs(t_obs,y_med(1,:),'LineWidth',1.1); hold on
stairs(t_obs,y_hat(1,:),'--','LineWidth',1.4); grid on
ylabel('\Delta i_{ds} [A]')
title('Medida ruidosa e saída estimada em i_{ds}')
legend('Medida com ruído','Estimado','Location','best')

subplot(2,1,2)
stairs(t_obs,y_med(2,:),'LineWidth',1.1); hold on
stairs(t_obs,y_hat(2,:),'--','LineWidth',1.4); grid on
ylabel('\Delta i_{qs} [A]')
xlabel('Tempo [s]')
title('Medida ruidosa e saída estimada em i_{qs}')
legend('Medida com ruído','Estimado','Location','best')

sgtitle('Estimador com ruído gaussiano nas medidas')
exportgraphics(gcf,'entrega3_medidas_ruido.png','Resolution',300)

%% 9) Variáveis que devem ficar no Workspace para o bloco MATLAB Function do Simulink
% Usar no bloco: Ad, Bd, Cd, Dd, Lobs, x0, y0, u0 e Ts_obs.
% entrar no observador com sinais incrementais:
% u_delta = [vd; vq] - u0
% y_delta = [ids; iqs] - y0

assignin('base','Ad',Ad);
assignin('base','Bd',Bd);
assignin('base','Cd',Cd);
assignin('base','Dd',Dd);
assignin('base','Lobs',Lobs);
assignin('base','Ts_obs',Ts_obs);
assignin('base','sigma_i',sigma_i);

%% 6) PROJETO DO LQI DISCRETO (COM INTEGRADOR NA VELOCIDADE)
% Objetivo: Eliminar o erro de regime permanente no rastreamento da velocidade.
% A técnica utilizada é o aumento do vetor de estados (Augmented State-Space),
% adicionando um integrador que acumula o erro de velocidade.

% 1. Sistema Aumentado Discreto
% O vetor de estados original (5x1) é expandido para (6x1) incluindo o estado integral.
% O integrador atua sobre a diferença entre a referência (wref) e a saída (wm).
C_wm = [0 0 0 0 1]; % Matriz C que seleciona apenas a velocidade (5º estado)

% 1. Sistema Aumentado Discreto (Planta + Integrador)
Ad_aug = [Gd, zeros(5,1);
         -C_wm*Ts, 1];
Bd_aug = [Hd; 0 0];

% 2. Sintonia Fina do LQI
% A ordem agora é: [psi_ds, psi_qs, psi_dr, psi_qr, wm, ERRO_INTEGRAL]
% A matriz Q define a penalidade para cada erro de estado.
% Qd(5,5) = 1e4: Prioriza o rastreamento rápido da velocidade.
% Qd(6,6) = 5e3: Prioriza a eliminação do erro de regime permanente (integrador).
% Rd(i,i) = 1: Penaliza o esforço de controle, garantindo que não solicitemos
% tensões além da capacidade física do inversor.

%Qd_aug = diag([1e2, 1e2, 10, 10, 1e4, 5e3]); 
%Rd_aug = diag([1, 1]);
Qd_aug = diag([1e2 1e2 10 10 8e3 5e3]);
Rd_aug = diag([25 25]);
%Qd_aug = diag([1e2 1e2 10 10 2e3 5e3]);
%Rd_aug = diag([30 30]);

% 3. Cálculo do Ganho Aumentado (LQI)
% O 'dlqr' encontra o ganho K que minimiza a função de custo quadrático.
% Isso garante um desempenho ótimo, equilibrando velocidade de resposta e economia de tensão.
K_aug = dlqr(Ad_aug, Bd_aug, Qd_aug, Rd_aug); % *Nota: Ajuste para Qd_aug/Rd_aug

% 4. Separação dos Ganhos para o Simulink
K_d = K_aug(:, 1:5) % Ganho proporcional (Matriz 2x5)
K_i = K_aug(:, 6)   % Ganho integral (Vetor 2x1)

disp('Novos ganhos gerados: K_d (Proporcional) e K_i (Integral)')


















%% =========================================================
%% 3) MODELO INTERNO COM INTEGRADOR EM i_qs

Ci = C(2,:);     % saida controlada pelo integrador: i_qs

Aaug = [A      zeros(5,1);
       -Ci     0];

Baug = [B;
        0 0];

Br_aug = [zeros(5,1);
          1];

Caug = [C zeros(2,1)];
Daug = zeros(2,1);

Co_aug = ctrb(Aaug,Baug);
rank_Co_aug = rank(Co_aug);

disp('Posto da matriz de controlabilidade do sistema aumentado =')
disp(rank_Co_aug)

disp('Valores singulares da matriz de controlabilidade aumentada =')
disp(svd(Co_aug))

P_aug = [-90 -100 -110 -120 -130 -50];

K_aug = place(Aaug,Baug,P_aug);

Kx = K_aug(:,1:5);
Ki = -K_aug(:,6);    % para escrever u = -Kx*x + Ki*xi

Acl_aug = Aaug - Baug*K_aug;
sys_int = ss(Acl_aug,Br_aug,Caug,Daug);

disp('Ganho aumentado K_aug =')
disp(K_aug)

disp('Ganho dos estados Kx =')
disp(Kx)

disp('Ganho integral Ki =')
disp(Ki)

disp('Autovalores de malha fechada com integrador =')
disp(eig(Acl_aug))

%% Resposta ao degrau - Modelo interno
[y_int,t] = step(sys_int,t_ctrl);

figure
subplot(2,1,1)
plot(t,y_int(:,1),'LineWidth',1.5)
grid on
ylabel('i_{ds} (A)')
title('Modelo interno - resposta em i_{ds}')
yline(0,'k--')

subplot(2,1,2)
plot(t,y_int(:,2),'LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Modelo interno - rastreamento de referência em i_{qs}')
yline(1,'k--')

sgtitle('Resposta ao degrau - controlador com modelo interno em i_{qs}')
exportgraphics(gcf,'int_step.png','Resolution',300)


%% Resposta com condicao inicial - Modelo interno
xaug0 = [x0; 0];

[y0_int,t] = initial(sys_int,xaug0,t_ctrl);

figure
subplot(2,1,1)
plot(t,y0_int(:,1),'LineWidth',1.5)
grid on
ylabel('i_{ds} (A)')
title('Modelo interno - condição inicial em i_{ds}')
yline(0,'k--')

subplot(2,1,2)
plot(t,y0_int(:,2),'LineWidth',1.5)
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Modelo interno - condição inicial em i_{qs}')
yline(0,'k--')

sgtitle('Resposta com condição inicial - modelo interno')
exportgraphics(gcf,'int_initial.png','Resolution',300)

%% =========================================================
%% 4) COMPARACAO DOS CONTROLADORES
%% =========================================================
%% 4.2 Comparação como RASTREADORES DE REFERÊNCIA
% PP e LQR usam compensacao de referencia Kr.
% Modelo interno rastreia apenas i_qs.

Kr_pp  = inv(dcgain(sys_pp));
Kr_lqr = inv(dcgain(sys_lqr));

sys_pp_ref  = sys_pp*Kr_pp;
sys_lqr_ref = sys_lqr*Kr_lqr;

[y_pp_ref,t]  = step(sys_pp_ref,t_ctrl);
[y_lqr_ref,t] = step(sys_lqr_ref,t_ctrl);
[y_int,t]     = step(sys_int,t_ctrl);

figure

subplot(2,1,1)
plot(t,squeeze(y_pp_ref(:,1,1)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_lqr_ref(:,1,1)),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
ylabel('i_{ds} (A)')
title('Rastreamento em i_{ds}')
legend('Alocação de polos + K_r','LQR + K_r','Location','best')

subplot(2,1,2)
plot(t,squeeze(y_pp_ref(:,2,2)),'LineWidth',1.5)
hold on
plot(t,squeeze(y_lqr_ref(:,2,2)),'LineWidth',1.5)
plot(t,y_int(:,2),'LineWidth',1.5)
yline(1,'k--','LineWidth',1.0,'HandleVisibility','off')
grid on
xlabel('Tempo (s)')
ylabel('i_{qs} (A)')
title('Rastreamento em i_{qs}')
legend('Alocação de polos + K_r','LQR + K_r','Modelo interno','Location','best')

sgtitle('Comparação dos controladores como rastreadores')

exportgraphics(gcf,'comparacao_rastreamento.png','Resolution',300)

