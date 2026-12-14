%% PRESTACIONES FRENTE A INCERTIDUMBRE PARAMETRICA Y FASE (I2O2)
% Ejecutar despues de estabilidad_cuatro_criterios.m; no limpiar workspace.
% Si existen las tablas IF, se verifica la regresion nominal a 10 s.
% Planta a T mediante ZOH, Kd fijo, referencia unitaria, condiciones nulas.
% RegNT: controlador completo rediscretizado a NT, todas las fases.
% Requiere MATLAB R2016b+ y Control/Robust Control Toolbox (usubs).
%% 1. Opciones
vel_PI = [4 10 20];             % m/s, velocidades CONSTANTES
Tend_PI = 10;                   % s
ventanaFinal_PI = 1;            % s
figuras_PI = true;
exportar_PI = false;
tol_PI = 1e-8;

req_PI={'Punc','Kd_IL','Pd_IL','Am_IL','Bm_IL','Cm_IL','Dm_IL', ...
    'Ts_IL','resultados_IL','tablaCriterios_IL'};
for k_PI=1:numel(req_PI)
    assert(exist(req_PI{k_PI},'var')==1,'Falta %s. Ejecutar los scripts previos.',req_PI{k_PI});
end
assert(all(isfinite(vel_PI)) && all(vel_PI>=4 & vel_PI<=20) && numel(unique(vel_PI))==numel(vel_PI));
assert(Tend_PI>ventanaFinal_PI && ventanaFinal_PI>0);
assert(abs(Tend_PI/Ts_IL-round(Tend_PI/Ts_IL))<1e-9);
assert(abs(Kd_IL.Ts-Ts_IL)<1e-12 && issiso(Kd_IL));
% Referencias opcionales: comprobar resultados ya calculados, si disponibles.
ref_PI=struct();
if exist('tablaFases_IF','var') && exist('t_IF','var') && ...
        abs(t_IF(end)-Tend_PI)<tol_PI
    ref_PI.fases=tablaFases_IF;
    ref_PI.temporal=tablaTemporal_IF;
end
if exist('rhoVel_IL','var') && exist('vel_IL','var')
    ref_PI.rho=rhoVel_IL; ref_PI.vel=vel_IL;
end
[tablaFases_PI,tablaResumen_PI,tablaPeor_PI,tablaSR_PI, ...
    tablaN7N8_PI,t_PI,r_PI,y_PI,u_PI,e_PI,validacion_PI]= ...
    pi_run(Punc,Kd_IL,Pd_IL,Am_IL,Bm_IL,Cm_IL,Dm_IL,Ts_IL, ...
    resultados_IL,tablaCriterios_IL,vel_PI,Tend_PI,ventanaFinal_PI,tol_PI,ref_PI);

%% 2. Presentacion
fprintf('\n--- REFERENCIAS SR POR VELOCIDAD ---\n'); disp(tablaSR_PI);
fprintf('\n--- %d SIMULACIONES (SR + IL + RegNT) ---\n',height(tablaFases_PI));
fprintf('Resumen: una fila por velocidad y configuracion.\n');
disp(tablaResumen_PI(:,{'Vx','Criterio','N','Jfase0','Jmin','Jmedio','Jmax', ...
    'FasePeor','ts2Max_s','FasesSinEstablecer2pct','Estable'}));
fprintf('\n--- PEOR CASO ENTRE VELOCIDADES Y FASES ---\n'); disp(tablaPeor_PI);
fprintf('\n--- DETALLE N=7 Y N=8 ---\n');
disp(tablaN7N8_PI(:,{'Vx','Criterio','N','Jmin','Jmedio','Jmax', ...
    'JErelMax','JUrelMax','FasePeor','EtapaPeor','ts2Max_s','eAbsMaxFinalPeor','Estable'}));
disp(validacion_PI);
if figuras_PI
    pi_plot(tablaResumen_PI,tablaPeor_PI,vel_PI);
end
if exportar_PI
    writetable(tablaFases_PI,'incertidumbre_todas_fases.csv');
    writetable(tablaResumen_PI,'incertidumbre_resumen_por_velocidad.csv');
    writetable(tablaPeor_PI,'incertidumbre_peor_caso.csv');
    writetable(tablaSR_PI,'incertidumbre_SR.csv');
    save('prestaciones_incertidumbre.mat','tablaFases_PI','tablaResumen_PI', ...
        'tablaPeor_PI','tablaSR_PI','tablaN7N8_PI','t_PI','r_PI','y_PI','u_PI','e_PI', ...
        'validacion_PI','vel_PI','Tend_PI','ventanaFinal_PI','Ts_IL','tablaCriterios_IL');
end

%% FUNCIONES LOCALES
function [TF,TR,TW,TS,TD,t,r,Y,U,E,V]=pi_run(Punc,Kd,PdNom,A,B,C,D,T,rrs,tc,vel,Tend,window,tol,ref)
assert(numel(rrs)==height(tc) && numel(unique(tc.ID))==height(tc));
assert(isscalar(find(strcmp(tc.Criterio,'SR'))));
assert(all(tc.EstableNominal));
if ismember('Valido',tc.Properties.VariableNames), assert(all(tc.Valido)); end
[Ako,Bko,Cko,Dko]=ssdata(Kd);
t=(0:round(Tend/T)).'*T; r=ones(size(t));
Ns=unique(tc.N(tc.N>1)); nv=numel(vel); nc=numel(rrs); nnt=numel(Ns);
% Identificadores positivos del lifting; negativos -N para RegNT.
ids=[tc.ID;-Ns]; crit=[tc.Criterio;repmat({'RegNT'},nnt,1)];
ns=[tc.N;Ns]; nmean=[tc.nMedio;size(Ako,1)./Ns];
% nMedio de RegNT es solo promedio de estados, NO coste de ejecucion.
metNames={'t10_s','t90_s','tr10_90_s','ts2pct_s','ts1pct_s', ...
    'Sobreoscilacion_pct','eFinal','eMedioFinal','eAbsMaxFinal', ...
    'yPicoPicoFinal','uPicoPicoFinal','uAbsMax','yFinal','uFinal','ErrorEquilibrioMaxFinal'};
nrows=nv*sum(ns); Y=zeros(numel(t),nrows); U=Y; E=Y;
data=nan(nrows,12); mets=nan(nrows,numel(metNames)); labels=cell(nrows,1); first=labels;
srdata=nan(nv,10); row=0;
errSR=0; errModal=0; errForced=0; errPhase=0; errLift=0; errNTDelay=0; errRhoGrid=NaN;
errNom=NaN; errNomF=NaN; errNomNT=NaN; nNomF=0; nNomNT=0; nGrid=0;
for iv=1:nv
    vx=vel(iv);
    Pv=usubs(Punc,'vx',vx);
    Pd=c2d(ss(Pv),T,'zoh');
    [Ap,Bp,Cp,Dp]=ssdata(Pd);
    assert(issiso(Pd) && norm(Dp,inf)<1e-12,'Planta no SISO estrictamente propia.');
    [ys,us,es]=pt_uniforme(Ap,Bp,Cp,Ako,Bko,Cko,Dko,1,r);
    JE0=sum(es.^2); JU0=sum(us.^2);
    assert(JE0>0 && JU0>0 && all(isfinite([ys;us;es])),'Normalizadores SR invalidos.');
    Ac=[Ap-Bp*Dko*Cp,Bp*Cko;-Bko*Cp,Ako]; Bc=[Bp*Dko;Bko];
    Cc=[Cp,zeros(1,size(Ako,1));-Dko*Cp,Cko]; Dc=[0;Dko];
    rhoSR=max(abs(eig(Ac))); assert(rhoSR<1,'SR inestable para vx=%g.',vx);
    z=lsim(ss(Ac,Bc,Cc,Dc,T),r,t);
    errSR=max([errSR,pt_err(ys,z(:,1)),pt_err(us,z(:,2))]);
    xss=(eye(size(Ac))-Ac)\Bc;
    yss=Cp*xss(1:size(Ap,1)); ess=1-yss;
    uss=Cko*xss(size(Ap,1)+1:end)+Dko*ess;
    assert(pt_err(ess,1/(1+dcgain(Pd)*dcgain(Kd)))<tol,'Equilibrio DC incompatible.');
    mm=if_metrics(t,ys,us,es,yss,window,T);
    srdata(iv,:)=[vx,JE0,JU0,rhoSR,yss,ess,uss,mm(3),mm(4),mm(7)];
    % Comparar la planta nominal por respuesta (no por coordenadas de estado).
    if abs(vx-10)<tol
        [ap0,bp0,cp0,dp0]=ssdata(PdNom);
        assert(norm(dp0,inf)<1e-12);
        [yn,un,en]=pt_uniforme(ap0,bp0,cp0,Ako,Bko,Cko,Dko,1,r);
        errNom=max([pt_err(ys,yn),pt_err(us,un),pt_err(es,en)]);
    end
    for ic=1:numel(ids)
        N=ns(ic); isNT=ic>nc;
        if ~isNT
            rr=rrs(ic); assert(rr.N==N && strcmp(rr.criterio,crit{ic}));
            % No reutilizar F nominal: reconstruccion para esta planta.
            [rr.F,rr.Phi,el]=il_lift(Pd,A,B,C,D,rr.slowGroups,N);
            errLift=max(errLift,el); rho0=max(abs(eig(rr.Phi)));
            if isfield(ref,'rho')
                k=find(abs(ref.vel(:)-vx)<tol);
                if isscalar(k) && size(ref.rho,2)==nc
                    d=abs(rho0-ref.rho(k,ic));
                    if isnan(errRhoGrid),errRhoGrid=d;else,errRhoGrid=max(errRhoGrid,d);end
                    nGrid=nGrid+1;
                end
            end
        else
            [AKN,BKN]=pt_zoh(Ako,Bko,N); [APN,BPN]=pt_zoh(Ap,Bp,N);
            rho0=max(abs(eig([APN-BPN*Dko*Cp,BPN*Cko;-BKN*Cp,AKN])));
        end
        for f=0:N-1
            row=row+1;
            if ~isNT
                [y,u,e,ef]=pt_i2o2(Ap,Bp,Cp,A,B,C,D,rr,r,f);
                errForced=max(errForced,ef);
                Phi=eye(size(rr.Phi));
                for k=0:N-1, Phi=rr.F{mod(k+f,N)+1}*Phi; end
                rho=max(abs(eig(Phi))); errPhase=max(errPhase,abs(rho-rho0));
                if isempty(rr.bloquesLentos),first{row}='SR';else,first{row}=sprintf('S%d',rr.bloquesLentos(f+1));end
                if N==1, errModal=max([errModal,pt_err(y,ys),pt_err(u,us),pt_err(e,es)]);end
            else
                [y,u,e]=pi_uniforme_fase(Ap,Bp,Cp,AKN,BKN,Cko,Dko,N,r,f);
                rho=rho0; ef=NaN; dly=mod(-f,N); first{row}=sprintf('Todos en k=%d',dly);
                % Con escalon y estados nulos, cambiar la fase de RegNT
                % equivale exactamente a retrasar su respuesta de fase cero.
                if f==0
                    yNT0=y; uNT0=u; eNT0=e;
                    [yb,ub,eb]=pt_uniforme(Ap,Bp,Cp,AKN,BKN,Cko,Dko,N,r);
                    errNTDelay=max([errNTDelay,pt_err(y,yb),pt_err(u,ub),pt_err(e,eb)]);
                else
                    dly=min(dly,numel(r));
                    errNTDelay=max([errNTDelay,pt_err(y,[zeros(dly,1);yNT0(1:end-dly)]), ...
                        pt_err(u,[zeros(dly,1);uNT0(1:end-dly)]), ...
                        pt_err(e,[ones(dly,1);eNT0(1:end-dly)])]);
                end
            end
            assert(all(isfinite([y;u;e])),'Respuesta no finita: vx=%g, ID=%d, fase=%d.',vx,ids(ic),f);
            je=sum(e.^2); ju=sum(u.^2); jer=je/JE0; jur=ju/JU0; j=(jer+jur)/2;
            data(row,:)=[vx,ids(ic),N,f,nmean(ic),je,ju,jer,jur,j,rho,ef];
            labels{row}=crit{ic}; Y(:,row)=y; U(:,row)=u; E(:,row)=e;
            mets(row,:)=if_metrics(t,y,u,e,yss,window,T);
            % Regresion de TODAS las fases nominales disponibles (no solo fase 0).
            if abs(vx-10)<tol && isfield(ref,'fases')
                if ~isNT
                    q=find(ref.fases.ID==ids(ic) & ref.fases.Fase==f & ref.fases.N==N & strcmp(ref.fases.Criterio,crit{ic}));
                    assert(isscalar(q),'Tabla IF no corresponde a las particiones actuales.');
                    d=max([pt_err(j,ref.fases.J(q)),pt_err(je,ref.fases.JE(q)),pt_err(ju,ref.fases.JU(q))]);
                    if isnan(errNomF),errNomF=d;else,errNomF=max(errNomF,d);end
                    nNomF=nNomF+1;
                elseif f==0
                    q=find(ref.temporal.ID==ids(ic) & ref.temporal.Fase==0 & ref.temporal.N==N);
                    assert(isscalar(q),'No se encuentra RegNT nominal anterior.');
                    d=max([pt_err(j,ref.temporal.J(q)),pt_err(je,ref.temporal.JE(q)),pt_err(ju,ref.temporal.JU(q))]);
                    if isnan(errNomNT),errNomNT=d;else,errNomNT=max(errNomNT,d);end
                    nNomNT=nNomNT+1;
                end
            end
        end
    end
    fprintf('Vx=%g m/s: %d simulaciones; JE_T=%.9g, JU_T=%.9g\n',vx,sum(ns),JE0,JU0);
end
assert(row==nrows);
TF=array2table(data,'VariableNames',{'Vx','ID','N','Fase','nMedio','JE','JU','JErel','JUrel','J','rhoPhi','ErrorLifting'});
TF.Criterio=labels; TF.PrimeraEtapa=first; TF.Estable=TF.rhoPhi<1;
TF=[TF,array2table(mets,'VariableNames',metNames)];
TS=array2table(srdata,'VariableNames',{'Vx','JE_T','JU_T','rhoSR','yss','ess','uss','tr_s','ts2pct_s','eFinal'});
% Cada fila de TF corresponde a la columna homonima de Y,U,E.
% Resumen por velocidad/configuracion. No ocultar fases sin establecimiento.
TR=TF([],{'Vx','ID','Criterio','N','nMedio'});
sumdata=nan(nv*numel(ids),16); sb=cell(size(sumdata,1),1); sw=sb; stable=false(size(sb)); ir=0;
for vx=vel(:).'
    for id=ids(:).'
        ii=find(TF.Vx==vx & TF.ID==id); v=TF.J(ii); ir=ir+1;
        [mn,ib]=min(v); [mx,iw]=max(v); iz=ii(TF.Fase(ii)==0); ts=TF.ts2pct_s(ii);
        TR=[TR;TF(ii(1),TR.Properties.VariableNames)]; %#ok<AGROW>
        sumdata(ir,:)=[TF.J(iz),mn,mean(v),mx,100*(mx-mn),TF.Fase(ii(ib)),TF.Fase(ii(iw)), ...
            min(TF.JErel(ii)),max(TF.JErel(ii)),min(TF.JUrel(ii)),max(TF.JUrel(ii)), ...
            pi_max_settle(ts),sum(isnan(ts)),max(TF.eAbsMaxFinal(ii)),max(TF.yPicoPicoFinal(ii)),max(TF.rhoPhi(ii))];
        sb{ir}=TF.PrimeraEtapa{ii(ib)};sw{ir}=TF.PrimeraEtapa{ii(iw)};stable(ir)=all(TF.Estable(ii));
    end
end
TR=[TR,array2table(sumdata,'VariableNames',{'Jfase0','Jmin','Jmedio','Jmax','RangoJ_pp','FaseMejor','FasePeor', ...
    'JErelMin','JErelMax','JUrelMin','JUrelMax','ts2Max_s','FasesSinEstablecer2pct','eAbsMaxFinalPeor','yPicoPicoFinalPeor','rhoPhiMax'}), ...
    table(sb,sw,stable,'VariableNames',{'EtapaMejor','EtapaPeor','Estable'})];
TD=TR(TR.N==7 | TR.N==8,:);
% Peor caso en las velocidades discretas ensayadas, no intervalo continuo.
TW=TR([],{'ID','Criterio','N','nMedio'}); wd=nan(numel(ids),10); wb=cell(numel(ids),1); ws=false(size(wb));
for k=1:numel(ids)
    ii=find(TF.ID==ids(k)); irs=find(TR.ID==ids(k)); [mx,iw]=max(TF.J(ii)); iw=ii(iw);
    TW=[TW;TR(irs(1),TW.Properties.VariableNames)]; %#ok<AGROW>
    wd(k,:)=[min(TF.J(ii)),mean(TR.Jmedio(irs)),mx,TF.Vx(iw),TF.Fase(iw), ...
        max(TF.JErel(ii)),max(TF.JUrel(ii)),pi_max_settle(TF.ts2pct_s(ii)), ...
        sum(isnan(TF.ts2pct_s(ii))),max(TF.eAbsMaxFinal(ii))];
    wb{k}=TF.PrimeraEtapa{iw}; ws(k)=all(TF.Estable(ii));
end
TW=[TW,array2table(wd,'VariableNames',{'Jmin','JmedioVelFases','Jmax','VxPeorJ','FasePeorJ','JErelMax','JUrelMax', ...
    'ts2Max_s','CasosSinEstablecer2pct','eAbsMaxFinalPeor'}),table(wb,ws,'VariableNames',{'EtapaPeorJ','Estable'})];
V=table(errSR,errModal,errForced,errLift,errPhase,errNTDelay,errRhoGrid,nGrid,errNom,errNomF,nNomF,errNomNT,nNomNT, ...
    'VariableNames',{'SRvsLsim','SRmodal','LiftingForzado','LiftingAutonomo','InvarianciaFase','RegNTDesfase','RhoVsMalla','NumRhoComparados', ...
    'SRnominal','RegresionIF','NumFasesIF','RegresionRegNT','NumRegNT'});
assert(all([errSR errModal errForced errLift errPhase errNTDelay]<tol),'Falla validacion numerica.');
opt=[errRhoGrid errNom errNomF errNomNT]; assert(all(opt(~isnan(opt))<tol),'Falla regresion con resultados anteriores.');
if any(~TF.Estable),warning('Hay configuraciones inestables; indices solo describen horizonte finito.');end
end

function z=pi_max_settle(v)
if any(isnan(v)),z=NaN;else,z=max(v);end
end

function [y,u,e]=pi_uniforme_fase(Ap,Bp,Cp,A,B,C,D,N,r,f)
% f es el estado del reloj en k=0. Actualiza cuando mod(k+f,N)==0.
% Se mantiene salida nula hasta primera actualizacion si f~=0.
xp=zeros(size(Ap,1),1); xc=zeros(size(A,1),1); uh=0;
y=zeros(size(r));u=y;e=y;
for k=1:numel(r)
    y(k)=Cp*xp;e(k)=r(k)-y(k);
    if mod(k-1+f,N)==0,uh=C*xc+D*e(k);xc=A*xc+B*e(k);end
    u(k)=uh;xp=Ap*xp+Bp*uh;
end
end

function pi_plot(TR,TW,vel)
names={'Modal speed','Static gain','CB coupling','Hankel HSV','RegNT'};
for vx=vel(:).'
    figure('Name',sprintf('Phase performance vx=%g m/s',vx));
    for p=1:2
        subplot(2,1,p);hold on;grid on;
        for c=1:numel(names)
            q=TR(TR.Vx==vx & strcmp(TR.Criterio,names{c}),:);q=sortrows(q,'N');
            if p==1,z=q.Jmedio;else,z=q.Jmax;end
            plot(q.N,100*(z-1),'o-','DisplayName',names{c});
        end
        xl=xlim;plot(xl,[0 0],'k--','DisplayName','RegT');
        xlabel('Interlacing factor N');legend('Location','best');
        if p==1,ylabel('100(mean J-1) (%)');else,ylabel('100(max J-1) (%)');end
        title(sprintf('Vx=%g m/s',vx));
    end
end
figure('Name','Worst J across tested velocities and phases');hold on;grid on;
for c=1:numel(names)
    q=TW(strcmp(TW.Criterio,names{c}),:);q=sortrows(q,'N');
    plot(q.N,100*(q.Jmax-1),'o-','DisplayName',names{c});
end
xl=xlim;plot(xl,[0 0],'k--','DisplayName','RegT');
xlabel('Interlacing factor N');ylabel('100(max J-1) (%)');legend('Location','best');
end

%% Funciones reutilizadas literalmente del script de fases validado
function v=if_metrics(t,y,u,e,yss,window,T)
% Las metricas de escalon se refieren a r=1, no a y(end).
t10=if_first(t,y>=0.1); t90=if_first(t,y>=0.9);
tr=t90-t10;
ts2=if_settle(t,e,0.02); ts1=if_settle(t,e,0.01);
last=t>=t(end)-window-T*1e-6;
yf=y(last); uf=u(last); ef=e(last);
v=[t10,t90,tr,ts2,ts1,100*max(0,max(y)-1),e(end),mean(ef), ...
    max(abs(ef)),max(yf)-min(yf),max(uf)-min(uf),max(abs(u)), ...
    y(end),u(end),max(abs(yf-yss))];
end

function z=if_first(t,flag)
i=find(flag,1,'first'); if isempty(i), z=NaN; else, z=t(i); end
end

function z=if_settle(t,e,tol)
i=find(abs(e)>tol,1,'last');
if isempty(i), z=t(1); elseif i==numel(t), z=NaN; else, z=t(i+1); end
end

%% FUNCIONES LOCALES: copia literal del programa temporal validado
function [AN,BN]=pt_zoh(A,B,N)
AN=eye(size(A)); BN=zeros(size(B));
for j=1:N, AN=A*AN; BN=A*BN+B; end
end

function [y,u,e]=pt_uniforme(Ap,Bp,Cp,A,B,C,D,N,r)
% A,B ya discretizados al periodo N*T. Planta siempre a T.
xp=zeros(size(Ap,1),1); xc=zeros(size(A,1),1); uh=0;
y=zeros(size(r)); u=y; e=y;
for k=1:numel(r)
    y(k)=Cp*xp; e(k)=r(k)-y(k);
    if mod(k-1,N)==0
        uh=C*xc+D*e(k); xc=A*xc+B*e(k);
    end
    u(k)=uh; xp=Ap*xp+Bp*uh;
end
end

function [y,u,e,err]=pt_i2o2(Ap,Bp,Cp,A,B,C,D,rr,r,phase0)
% Recurrencia directa (no usa F para propagar). Comparacion separada con F.
N=rr.N; groups=rr.slowGroups; ng=numel(groups);
assert((ng==0 && N==1) || ng==N,'Numero de etapas incompatible.');
np=size(Ap,1); nc=size(A,1); nx=np+nc+ng;
fast=setdiff(1:nc,[groups{:}],'stable');
AN=cell(1,ng); BN=AN;
for q=1:ng, ii=groups{q}; [AN{q},BN{q}]=pt_zoh(A(ii,ii),B(ii),N); end
xp=zeros(np,1); xc=zeros(nc,1); h=zeros(ng,1); XL=zeros(nx,1);
% Matrices de referencia de entrada y salida de cada fase, usando el F
% autonomo validado previamente. X+ = F*X + G*r; u=U*X+D*r.
G=cell(1,N); U=G;
for j=1:N
    gj=zeros(nx,1); gj(1:np)=Bp*D; gj(np+fast)=B(fast);
    uj=zeros(1,nx); uj(1:np)=-D*Cp; uj(np+fast)=C(fast); uj(np+nc+1:end)=1;
    if ng>0
        ii=groups{j}; gj(np+ii)=BN{j}; uj(np+ii)=C(ii); uj(np+nc+j)=0;
    end
    G{j}=gj; U{j}=uj;
    assert(isequal(size(rr.F{j}),[nx nx]),'Dimension de F incompatible.');
end
y=zeros(size(r)); u=y; e=y; err=0;
for k=1:numel(r)
    j=mod(k-1+phase0,N)+1;
    y(k)=Cp*xp; e(k)=r(k)-y(k);
    if ng>0
        ii=groups{j}; h(j)=C(ii)*xc(ii); % salida previa al avance del estado
        xc(ii)=AN{j}*xc(ii)+BN{j}*e(k);
    end
    u(k)=C(fast)*xc(fast)+D*e(k)+sum(h);
    xc(fast)=A(fast,fast)*xc(fast)+B(fast)*e(k);
    xp=Ap*xp+Bp*u(k);
    % Validacion forzada: comparar salida, control y todos los estados.
    err=max([err,pt_err(y(k),Cp*XL(1:np)),pt_err(u(k),U{j}*XL+D*r(k))]);
    XL=rr.F{j}*XL+G{j}*r(k);
    err=max(err,pt_err([xp;xc;h],XL));
end
end

function v=pt_err(a,b)
v=norm(a-b,inf)/max([1,norm(a,inf),norm(b,inf)]);
end

%% Lifting reutilizado literalmente del script de estabilidad
function [F,Phi,errMax] = il_lift(Pd,A,B,C,D,groups,N)
% groups{j} contiene TODOS los indices de estado del bloque de la fase j.
% X=[xp; xc_modal; h]; una memoria escalar por bloque (salida SISO).
% I2O2: salida anterior a actualizacion, aplicada en la fase activa.
[Ap,Bp,Cp,Dp]=ssdata(Pd);
assert(norm(Dp,inf)<1e-12,'La planta debe ser estrictamente propia.');
np=size(Ap,1); nc=size(A,1); ng=numel(groups); nx=np+nc+ng;
assert((ng==0 && N==1) || ng==N,'Una etapa por bloque modal lento.');
ip=1:np; ic=np+(1:nc); ih=np+nc+(1:ng);
slow=[groups{:}]; fast=setdiff(1:nc,slow,'stable');
E=zeros(1,nx); E(ip)=-Cp;
% Rediscretizacion ZOH por bloque. No invertir I-A ni usar polinomios.
AN=cell(1,ng); BN=cell(1,ng);
for q=1:ng
    ii=groups{q}; Ai=A(ii,ii); Bi=B(ii);
    AA=eye(numel(ii)); BB=zeros(numel(ii),1);
    for k=1:N
        AA=Ai*AA; BB=Ai*BB+Bi;
    end
    AN{q}=AA; BN{q}=BB;
end
F=cell(1,N); Phi=eye(nx); errMax=0;
for j=1:N
    U=D*E; U(ic(fast))=U(ic(fast))+C(fast);
    U(ih)=1; % salidas lentas retenidas antes de la fase
    if ng>0
        ii=groups{j}; U(ih(j))=0;
        U(ic(ii))=U(ic(ii))+C(ii);
    end
    M=eye(nx);
    M(ip,:)=Bp*U; M(ip,ip)=M(ip,ip)+Ap;
    M(ic(fast),:)=B(fast)*E;
    M(ic(fast),ic(fast))=M(ic(fast),ic(fast))+A(fast,fast);
    if ng>0
        M(ic(ii),:)=BN{j}*E;
        M(ic(ii),ic(ii))=M(ic(ii),ic(ii))+AN{j};
        M(ih(j),:)=0; M(ih(j),ic(ii))=C(ii);
    end
    F{j}=M; Phi=M*Phi;
    if nargout>2
        for k=1:nx
            x=zeros(nx,1); x(k)=1;
            y=il_direct_step(x,Ap,Bp,Cp,A,B,C,D,groups,fast,N,j);
            errMax=max(errMax,norm(M*x-y,inf)/max(1,norm(y,inf)));
        end
    end
end
if nargout>2
    % Validar todas las columnas del producto, por recurrencia independiente.
    for k=1:nx
        x=zeros(nx,1); x(k)=1; y=x;
        for j=1:N
            y=il_direct_step(y,Ap,Bp,Cp,A,B,C,D,groups,fast,N,j);
        end
        errMax=max(errMax,norm(Phi*x-y,inf)/max(1,norm(y,inf)));
    end
    assert(errMax<1e-9,'Falla la validacion del modelo lifted.');
end
end

function y=il_direct_step(x,Ap,Bp,Cp,A,B,C,D,groups,fast,N,j)
% Recurrencia independiente: avanzar N pasos con entrada constante.
np=size(Ap,1); nc=size(A,1); xp=x(1:np);
xc=x(np+(1:nc)); h=x(np+nc+1:end);
e=-Cp*xp; xnew=xc; hnew=h;
if ~isempty(groups)
    ii=groups{j}; hnew(j)=C(ii)*xc(ii); v=xc(ii);
    for k=1:N, v=A(ii,ii)*v+B(ii)*e; end
    xnew(ii)=v;
end
u=C(fast)*xc(fast)+D*e+sum(hnew);
xnew(fast)=A(fast,fast)*xc(fast)+B(fast)*e;
y=[Ap*xp+Bp*u; xnew; hnew];
end

