
clear
s=tf('s')
%% Model Zhang
% Sampling time
dt = 0.01;
%System parameters
m=995;
a=1.233;
b=1.327;
Caf=41e3;
l=2.56;
Iz=1760;
V=10;
vx=10;
Car=47e3;

g = 9.81;
vx = ureal('vx',10,'Range',[4,20])
a1=m*vx*a*Caf;
A1=m*a*Caf;
a2=l*Caf*Car;
A2=a2;
B1=m*Iz;
b2=Iz*(Caf+Car)+m*((a^2)*Caf+(b^2)*Car);
B2=b2;
B3=(Caf*Car)*(l^2)+(m*vx*vx*(b*Car-a*Caf));

P=((vx*A1*s)+A2)/(vx*B1*s^2+B2*s+((1/vx)*B3))

Punc = P;
Punc.uncertainty
Puncnominal=Punc.NominalValue
Pn=tf(Puncnominal)



rng('default');% the random number generator is seeded for repeatability
NumSistemasPrueba=50;
muchosP=usample(Punc,NumSistemasPrueba);
%step(muchosP), grid on
freqi=[0.01:0.1:100];
mPf=frd(muchosP,freqi); %frequency-response data model
[Pr,Info]=ucover(mPf,Puncnominal,3);
Pr.Uncertainty

% Definir nombres de entrada/salida
% Punc.InputName = 'u';
% Punc.OutputName = 'y';
Pr.InputName = 'u';
Pr.OutputName = 'y';
%% 2. Funciones de peso

Wp=300*(((s/1)+1)/((s/0.001)+1))
Wp.InputName = 'e';          % error e = r - y
Wp.OutputName = 'z1';

% penaliza control
MaxU=0.5*6*5*0.54* ((s/10)+1)/((s/0.1)+1);
Wu=(1/MaxU);
Wu.InputName = 'u';          % entrada de control
Wu.OutputName = 'z2';

%% 3. Bloques de suma
% e = r - y
Sum1 = sumblk('e = r - y');

% z1 = Wp * e, z2 = Wu * u
% u = Kout (desde controlador, se define en dksyn)
% El controlador actuará sobre 'y' para generar 'u'
% No se necesita definir u = -Kout, ya que se incluye en el lazo cerrado

%% 4. Conectar el sistema
% Entradas al sistema generalizado: r (referencia), u (entrada del actuador)
% Salidas: z1 (error penalizado), z2 (control penalizado), y (para medición)

% G = connect(Punc, Wp, Wu, Sum1, {'r','u'}, {'z1','z2','e'});
% Gsinpesos = connect(Punc, Sum1, {'r','u'}, {'y','u','e'});

G = connect(Pr, Wp, Wu, Sum1, {'r','u'}, {'z1','z2','e'});
Gsinpesos = connect(Pr, Sum1, {'r','u'}, {'y','u','e'});
%% 5. Aplicar síntesis μ (dksyn)
nmeas = 1;  % número de mediciones (y)
nctrl = 1;  % número de señales de control (u)

opts=musynOptions('MixedMu','on');
[K, CLperf] = musyn(G, nmeas, nctrl,opts);


 BC=lft(Gsinpesos,K);
 figure(77)
 step(BC,3.5)

 isstable(BC)
 stabmarg=robuststab(BC)

Prnominal=Pr.nominal;
Prnominal=Pn;

Kred=balred(K,6);
BCred=lft(G,Kred);
figure(77)
step(BCred)

figure(78)
L = Pn*K;                   % función de lazo abierto
S = feedback(1, L);        % sensibilidad
Te = feedback(L, 1);        % complemento de sensibilidad
step(Te)
hold

L = Pn*Kred;                   % función de lazo abierto
S = feedback(1, L);        % sensibilidad
Te = feedback(L, 1);        % complemento de sensibilidad
step(Te)

Kd = c2d(ss(K),0.01,'tustin');

format long g
pole(K)
pole(Kd)

isstable(K)
isstable(Kd)
Pnd = c2d(ss(Pn),0.01,'zoh');

Ldd = Pnd*Kd;
Sdd = feedback(1,Ldd);
Tedd = feedback(Ldd,1);

pole(Tedd)
isstable(Tedd)

figure
step(Tedd,10)
grid on
%% siguiente parte
T = 0.01;

Kc = ss(K);
Pc = ss(Pn);

Pd = c2d(Pc,T,'zoh');

Kdt = c2d(Kc,T,'tustin');
Kdz = c2d(Kc,T,'zoh');

CLc = feedback(Pc*Kc,1);
CLdt = feedback(Pd*Kdt,1);
CLdz = feedback(Pd*Kdz,1);

format long g

disp('Polos del regulador ZOH')
pole(Kdz)

disp('Polos del bucle cerrado ZOH')
pole(CLdz)

disp('Estabilidad Tustin y ZOH')
[isstable(CLdt), isstable(CLdz)]

disp('Radios espectrales')
[max(abs(pole(CLdt))), max(abs(pole(CLdz)))]

figure
step(CLc,CLdt,CLdz,3.5)
legend('Continuo','Tustin','ZOH')
grid on

%% ESTABILIDAD FRENTE A VARIACIONES DE VELOCIDAD

T = 0.01;
vel = linspace(4,20,81);

rho_tustin = zeros(size(vel));
rho_zoh = zeros(size(vel));

Kdt = c2d(ss(K),T,'tustin');
Kdz = c2d(ss(K),T,'zoh');

for i = 1:length(vel)

    Pv = usubs(Punc,'vx',vel(i));
    Pdv = c2d(ss(Pv),T,'zoh');

    BCt = feedback(Pdv*Kdt,1);
    BCz = feedback(Pdv*Kdz,1);

    rho_tustin(i) = max(abs(pole(BCt)));
    rho_zoh(i) = max(abs(pole(BCz)));

end

figure
plot(vel,rho_tustin,'b','LineWidth',1.5)
hold on
plot(vel,rho_zoh,'k--','LineWidth',1.5)
yline(1,'r--')
xlabel('Longitudinal velocity (m/s)')
ylabel('Spectral radius')
legend('Tustin','ZOH','Stability limit')
grid on

[rhomax_tustin,it] = max(rho_tustin);
[rhomax_zoh,iz] = max(rho_zoh);

disp('Peor caso Tustin: velocidad y radio espectral')
[vel(it),rhomax_tustin]

disp('Peor caso ZOH: velocidad y radio espectral')
[vel(iz),rhomax_zoh]

disp('Estabilidad en todas las plantas evaluadas')
[all(rho_tustin<1),all(rho_zoh<1)]

%% Quedarse con discretización zoh y regulador de orden 11
save datosv1