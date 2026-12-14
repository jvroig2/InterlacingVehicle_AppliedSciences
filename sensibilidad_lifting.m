%% SENSIBILIDAD Y SENSIBILIDAD COMPLEMENTARIA: INTERLACING I2O2
% Applied Sciences. Ejecutar tras estabilidad_cuatro_criterios.m.
% No cambia regulador, rankings, particiones ni resultados anteriores.
% Normas Hinf de los operadores discretos levantados (energia l2).
% No se calculan armonicos, bounds QFT ni especificaciones ponderadas.
% Requiere Control System Toolbox y Robust Control Toolbox (usubs).

%% 1. Opciones
vel_SL = 4:0.2:20;
tolPico_SL = 1e-6;
tolVal_SL = 1e-8;
figuras_SL = true;
exportar_SL = false;

req_SL={'Pd_IL','Kd_IL','Am_IL','Bm_IL','Cm_IL','Dm_IL','Ts_IL', ...
    'Punc','resultados_IL','tablaCriterios_IL','vel_IL','rhoVel_IL'};
for k_SL=1:numel(req_SL)
    assert(exist(req_SL{k_SL},'var')==1,'Falta %s. Ejecutar scripts previos.',req_SL{k_SL});
end
[tablaSensNom_SL,tablaSensPeor_SL,tablaSensMalla_SL,validacion_SL,datos_SL] = ...
    sl_run(Pd_IL,Kd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL,Ts_IL,Punc, ...
    resultados_IL,tablaCriterios_IL,vel_SL,vel_IL,rhoVel_IL,tolPico_SL,tolVal_SL);
fprintf('\n--- PICOS DE S Y T: PLANTA NOMINAL ---\n');disp(tablaSensNom_SL);
fprintf('\n--- PICOS MAXIMOS EN LA MALLA DE VELOCIDADES ---\n');disp(tablaSensPeor_SL);
fprintf('\n--- VALIDACIONES ---\n');disp(validacion_SL);
if figuras_SL,sl_plot(tablaSensPeor_SL,datos_SL);end
if exportar_SL
    writetable(tablaSensNom_SL,'sensibilidad_nominal.csv');
    writetable(tablaSensPeor_SL,'sensibilidad_peor_caso.csv');
    writetable(tablaSensMalla_SL,'sensibilidad_malla.csv');
    save('sensibilidad_lifting_resultados.mat','tablaSensNom_SL','tablaSensPeor_SL', ...
        'tablaSensMalla_SL','validacion_SL','datos_SL','Ts_IL','vel_SL','tolPico_SL');
end

%% 2. Analisis principal
function [Nom,Worst,All,V,Data]=sl_run(Pnom,Kd,A,B,C,D,T,Punc,rr,tc,vel,velOld,rhoOld,tp,tv)
assert(issiso(Pnom)&&issiso(Kd)&&abs(Pnom.Ts-T)<1e-12&&abs(Kd.Ts-T)<1e-12);
assert(norm(D,inf)<1e-12,'Se esperaba D=0 en el regulador validado.');
assert(numel(rr)==height(tc)&&size(rhoOld,2)==height(tc));
assert(all(isfinite(vel))&&all(vel>=4 & vel<=20));
vel=unique([vel(:);10]); nv=numel(vel); nc=height(tc);
nom=find(vel==10,1); sr=find(strcmp(tc.Criterio,'SR'));assert(isscalar(sr));
assert(tc.N(sr)==1&&all(tc.N>=1)&&numel(unique(tc.ID))==nc);
ks=cell(nc,1); ssnom=ks; ttnom=ks;
for ic=1:nc
    assert(rr(ic).N==tc.N(ic)&&strcmp(rr(ic).criterio,tc.Criterio{ic}));
    ks{ic}=sl_controller(A,B,C,D,rr(ic).slowGroups,rr(ic).N,T);
    % Regresion EXACTA en las coordenadas de la planta nominal anterior.
    [F,~,Phi]=sl_closed(Pnom,A,B,C,D,rr(ic).slowGroups,rr(ic).N);
    ep=sl_rel(Phi,rr(ic).Phi);
    for j=1:rr(ic).N,ep=max(ep,sl_rel(F{j},rr(ic).F{j}));end
    assert(ep<tv,'No se recupera el lifting nominal: ID %d.',tc.ID(ic));
    if ic==1,errF=ep;else,errF=max(errF,ep);end
end
M=zeros(nv,nc,5); % Ms,Mt,wS,wT,rhoPhi
errOL=0;errId=0;errPeak=0;errSR=0;errRho=0;nRho=0;errLiftSR=0;
% Frecuencias de validacion en rad por metaperiodo, incluidos DC y Nyquist.
qtest=[0 1e-5 1e-3 .01 .05 .2 .7 1.5 pi];
[Ak,Bk,Ck,Dk]=ssdata(Kd);
assert(norm(Dk,inf)<1e-12);
for iv=1:nv
    vx=vel(iv);
    Pd=c2d(ss(usubs(Punc,'vx',vx)),T,'zoh');
    [Ap,Bp,Cp,Dp]=ssdata(Pd);assert(norm(Dp,inf)<1e-12);
    % SR en coordenadas ORIGINALES, sin utilizar realizacion modal.
    Ac=[Ap-Bp*Dk*Cp,Bp*Ck;-Bk*Cp,Ak];
    Bc=[Bp*Dk;Bk];Cy=[Cp,zeros(1,size(Ak,1))];
    S0=ss(Ac,Bc,-Cy,1,T);T0=ss(Ac,Bc,Cy,0,T);
    assert(max(abs(eig(Ac)))<1,'SR inestable a vx=%g.',vx);
    [ms0,~,e1]=sl_peak(S0,tp);[mt0,~,e2]=sl_peak(T0,tp);
    errPeak=max([errPeak,e1,e2]);
    % Planta lifted para cada metaperiodo (se reutiliza entre criterios).
    Pcache=cell(max(tc.N),1);
    for n=unique(tc.N(:)).',Pcache{n}=sl_lti(Pd,n);end
    for ic=1:nc
        n=tc.N(ic); h=n*T; I=eye(n);
        [F,G,Phi]=sl_closed(Pd,A,B,C,D,rr(ic).slowGroups,n);
        rho=max(abs(eig(Phi)));assert(rho<1,'IL inestable: vx=%g, ID=%d.',vx,tc.ID(ic));
        % Lifting cerrado directo: entradas r_j, salidas e_j,y_j.
        [Ssys,Tsys]=sl_outputs(Pd,n,T,Phi,F,G);
        [ms,ws,e1]=sl_peak(Ssys,tp);[mt,wt,e2]=sl_peak(Tsys,tp);
        errPeak=max([errPeak,e1,e2]);M(iv,ic,:)=reshape([ms mt ws wt rho],1,1,5);
        % Validacion independiente por composicion de planta y controlador
        % levantados en lazo abierto. Se comprueban tambien los dos picos.
        wtest=unique([qtest/h,ws,wt]);
        for w=wtest
            z=exp(1i*w*h);
            L=evalfr(Pcache{n},z)*evalfr(ks{ic},z);
            So=(I+L)\I; To=L*So;
            Sc=evalfr(Ssys,z);Tc=evalfr(Tsys,z);
            errOL=max([errOL,sl_rel(So,Sc),sl_rel(To,Tc)]);
            errId=max(errId,sl_rel(Sc+Tc,I));
            if ic==sr
                % Referencia escalar convencional, tambien independiente.
                l=evalfr(Pd,z)*evalfr(Kd,z);
                errSR=max([errSR,sl_rel(Sc,1/(1+l)),sl_rel(Tc,l/(1+l))]);
            end
        end
        if ic==sr
            errSR=max([errSR,abs(ms-ms0)/max(1,ms0),abs(mt-mt0)/max(1,mt0)]);
        end
        io=find(abs(velOld(:)-vx)<1e-9,1);
        if ~isempty(io)
            errRho=max(errRho,abs(rho-rhoOld(io,ic)));nRho=nRho+1;
        end
        if iv==nom,ssnom{ic}=Ssys;ttnom{ic}=Tsys;end
    end
    % La norma l2 NO cambia al agrupar N muestras del SR. Validar todos N
    % para cada velocidad, sin calcular ninguna contribucion armonica.
    for n=unique(tc.N(:)).'
        if n==1,continue;end
        [a,~,e1]=sl_peak(sl_lti(S0,n),tp);
        [b,~,e2]=sl_peak(sl_lti(T0,n),tp);
        errPeak=max([errPeak,e1,e2]);
        errLiftSR=max([errLiftSR,abs(a-ms0)/max(1,ms0),abs(b-mt0)/max(1,mt0)]);
    end
    if iv==1||iv==nv||mod(iv,10)==0
        fprintf('Vx=%g m/s (%d/%d): %d configuraciones estables.\n',vx,iv,nv,nc);
    end
end
assert(max([errF,errOL,errId,errRho])<tv,'Falla validacion matricial/frecuencial.');
assert(max([errSR,errLiftSR,errPeak])<max(tv,10*tp),'Falla validacion de picos SR/Hinf.');
% Tablas: frecuencias en rad/s, referidas al sistema levantado.
base=tc(:,{'ID','Criterio','N','nMedio'});
Nom=base;Nom.Ms=reshape(M(nom,:,1),[],1);Nom.Mt=reshape(M(nom,:,2),[],1);
Nom.wMs=reshape(M(nom,:,3),[],1);Nom.wMt=reshape(M(nom,:,4),[],1);
Nom.Msrel=Nom.Ms/Nom.Ms(sr);Nom.Mtrel=Nom.Mt/Nom.Mt(sr);
Worst=base;
[ms,is]=max(M(:,:,1),[],1);[mt,it]=max(M(:,:,2),[],1);
Worst.MsMax=ms(:);Worst.MtMax=mt(:);Worst.VxMs=vel(is(:));Worst.VxMt=vel(it(:));
Worst.wMs=nan(nc,1);Worst.wMt=nan(nc,1);
for ic=1:nc,Worst.wMs(ic)=M(is(ic),ic,3);Worst.wMt(ic)=M(it(ic),ic,4);end
% Peores valores RELATIVOS al SR de la MISMA velocidad (no cociente de maximos).
rs=bsxfun(@rdivide,M(:,:,1),M(:,sr,1));rt=bsxfun(@rdivide,M(:,:,2),M(:,sr,2));
[rsmax,irs]=max(rs,[],1);[rtmax,irt]=max(rt,[],1);
Worst.MsrelMax=rsmax(:);Worst.MtrelMax=rtmax(:);
Worst.VxMsrel=vel(irs(:));Worst.VxMtrel=vel(irt(:));
Worst.rhoPhiMax=max(M(:,:,5),[],1).';Worst.Estable=Worst.rhoPhiMax<1;
All=base(repelem((1:nc)',nv),:);All.Vx=repmat(vel,nc,1);
All.Ms=reshape(M(:,:,1),[],1);All.Mt=reshape(M(:,:,2),[],1);
All.wMs=reshape(M(:,:,3),[],1);All.wMt=reshape(M(:,:,4),[],1);
All.Msrel=rs(:);All.Mtrel=rt(:);All.rhoPhi=reshape(M(:,:,5),[],1);
V=table(nv,nc,nv*nc,nRho,errF,errOL,errId,errRho,errSR,errLiftSR,errPeak, ...
 'VariableNames',{'NumVel','NumConfig','NumCasos','NumRegresionRho','ErrorF_PhiNominal', ...
 'ErrorLazoAbiertoCerrado','ErrorSmasT','ErrorRhoPrevio','ErrorSR','ErrorPicoSRLifted','ErrorPicoEvaluado'});
Data=struct('vel',vel,'T',T,'Ms',M(:,:,1),'Mt',M(:,:,2),'wMs',M(:,:,3),'wMt',M(:,:,4), ...
    'rhoPhi',M(:,:,5),'Snom',{ssnom},'Tnom',{ttnom},'base',base,'sr',sr);
end

%% 3. Pico Hinf (sistema estable) y comprobacion en frecuencia
function [g,w,err]=sl_peak(sys,tol)
[g,w]=getPeakGain(sys,tol);
assert(isfinite(g)&&g>=0,'Pico no finito.');
h=sys.Ts;wn=pi/h;
if ~isfinite(w)
    % Si el algoritmo devuelve frecuencia indefinida (p.ej. ganancia plana),
    % se exige que algun punto de comprobacion recupere el pico informado.
    ww=linspace(0,wn,101);v=zeros(size(ww));
    for j=1:numel(ww),v(j)=norm(evalfr(sys,exp(1i*ww(j)*h)),2);end
    [~,j]=max(v);w=ww(j);
else
    w=abs(mod(w+wn,2*wn)-wn); % frecuencia principal del sistema lifted
end
v=norm(evalfr(sys,exp(1i*w*h)),2);
err=abs(g-v)/max(1,g);
end

%% 4. Lifting LTI ordinario y controlador I2O2 independiente
function G=sl_lti(F,n)
[A,B,C,D]=ssdata(ss(F));nx=size(A,1);
assert(issiso(F));
AA=A^n;BB=zeros(nx,n);CC=zeros(n,nx);DD=zeros(n);
for j=1:n
    BB(:,j)=A^(n-j)*B;CC(j,:)=C*A^(j-1);DD(j,j)=D;
    for k=1:j-1,DD(j,k)=C*A^(j-k-1)*B;end
end
G=ss(AA,BB,CC,DD,n*F.Ts);
end

function K=sl_controller(A,B,C,D,groups,n,T)
% Rama lenta: estado [x_i;h_i]. Antes de fase j: salida retenida h_i.
% Desde fase j inclusive: salida C_i*x_i anterior a actualizacion.
% Al terminar el metaperiodo: x_i+=A_i^n*x_i+B_i,n*e_j; h_i+=C_i*x_i.
ng=numel(groups);assert((ng==0&&n==1)||ng==n);
fast=setdiff(1:size(A,1),[groups{:}],'stable');
K=sl_lti(ss(A(fast,fast),B(fast),C(fast),D,T),n);
for j=1:ng
    ii=groups{j};m=numel(ii);[An,Bn]=sl_zoh(A(ii,ii),B(ii),n);
    Aa=[An,zeros(m,1);C(ii),0];Ba=zeros(m+1,n);Ba(1:m,j)=Bn;
    Ca=zeros(n,m+1);Ca(1:j-1,end)=1;Ca(j:end,1:m)=repmat(C(ii),n-j+1,1);
    K=K+ss(Aa,Ba,Ca,zeros(n),n*T);
end
end

%% 5. Lifting cerrado, con las matrices de fase del programa validado
function [F,G,Phi]=sl_closed(Pd,A,B,C,D,groups,n)
[Ap,Bp,Cp,Dp]=ssdata(Pd);assert(norm(Dp,inf)<1e-12);
np=size(Ap,1);nc=size(A,1);ng=numel(groups);nx=np+nc+ng;
assert((ng==0&&n==1)||ng==n);
ip=1:np;ic=np+(1:nc);ih=np+nc+(1:ng);
fast=setdiff(1:nc,[groups{:}],'stable');E=zeros(1,nx);E(ip)=-Cp;
F=cell(1,n);G=F;Phi=eye(nx);
for j=1:n
    U=D*E;U(ic(fast))=U(ic(fast))+C(fast);U(ih)=1;
    gj=zeros(nx,1);gj(ip)=Bp*D;gj(ic(fast))=B(fast);
    if ng>0,ii=groups{j};U(ih(j))=0;U(ic(ii))=U(ic(ii))+C(ii);end
    M=eye(nx);M(ip,:)=Bp*U;M(ip,ip)=M(ip,ip)+Ap;
    M(ic(fast),:)=B(fast)*E;M(ic(fast),ic(fast))=M(ic(fast),ic(fast))+A(fast,fast);
    if ng>0
        [An,Bn]=sl_zoh(A(ii,ii),B(ii),n);
        M(ic(ii),:)=Bn*E;M(ic(ii),ic(ii))=M(ic(ii),ic(ii))+An;
        M(ih(j),:)=0;M(ih(j),ic(ii))=C(ii);gj(ic(ii))=Bn;
    end
    F{j}=M;G{j}=gj;Phi=M*Phi;
end
end

function [S,Tc]=sl_outputs(Pd,n,T,AA,F,G)
% X_j=Q*X_0+R*r_frame. y_j=C_y*X_j; e_j=r_j-y_j.
% Recorrer cronologicamente las fases para obtener B,C,D del metaperiodo.
[Ap,~,Cp,~]=ssdata(Pd);nx=size(AA,1);Cy=[Cp zeros(1,nx-size(Ap,1))];
Q=eye(nx);R=zeros(nx,n);CC=zeros(n,nx);DD=zeros(n);
for j=1:n
    CC(j,:)=Cy*Q;DD(j,:)=Cy*R;
    R=F{j}*R;R(:,j)=R(:,j)+G{j};Q=F{j}*Q;
end
Tc=ss(AA,R,CC,DD,n*T);S=ss(AA,R,-CC,eye(n)-DD,n*T);
end

function [An,Bn]=sl_zoh(A,B,n)
An=eye(size(A));Bn=zeros(size(B));
for j=1:n,An=A*An;Bn=A*Bn+B;end
end
function e=sl_rel(a,b)
e=norm(a-b,inf)/max([1,norm(a,inf),norm(b,inf)]);
end

%% 6. Figuras compactas: maximos y dos ejemplos nominales
function sl_plot(W,D)
criteria={'Modal speed','Static gain','CB coupling','Hankel HSV'};
figure('Name','Worst-case lifted sensitivity peaks','Color','w');
for j=1:2
    subplot(1,2,j);hold on;grid on;
    if j==1,v=W.MsMax;yl='M_S';else,v=W.MtMax;yl='M_T';end
    for k=1:4,ii=strcmp(W.Criterio,criteria{k});plot(W.N(ii),v(ii),'-o','DisplayName',criteria{k});end
    yline(v(D.sr),'k--','DisplayName','SR');xlabel('Interlacing factor N');ylabel(yl);
    legend('Location','best');title('Maximum over velocity grid');
end
figure('Name','Nominal lifted singular-value responses','Color','w');
for q=1:2
    if q==1,n=7;crit='CB coupling';else,n=8;crit='Hankel HSV';end
    i=find(D.base.N==n&strcmp(D.base.Criterio,crit),1);if isempty(i),continue;end
    h=n*D.T;w=unique([logspace(-3,log10(pi/h),500),linspace(.01,pi/h,500)]);
    Sref=sl_lti(D.Snom{D.sr},n);Tref=sl_lti(D.Tnom{D.sr},n);
    for j=1:2
        subplot(2,2,(j-1)*2+q);hold on;grid on;
        if j==1,ref=Sref;sys=D.Snom{i};yl='Largest singular value of S';else,ref=Tref;sys=D.Tnom{i};yl='Largest singular value of T';end
        a=freqresp(ref,w);b=freqresp(sys,w);va=zeros(size(w));vb=va;
        for k=1:numel(w),va(k)=norm(a(:,:,k),2);vb(k)=norm(b(:,:,k),2);end
        semilogx(w,va,'k','DisplayName','SR lifted');semilogx(w,vb,'r--','DisplayName',sprintf('%s N=%d',crit,n));
        set(gca,'XScale','log');xlim([min(w) max(w)]);xlabel('Lifted angular frequency (rad/s)');ylabel(yl);legend('Location','best');
    end
end
end
