%% PRESTACIONES TEMPORALES: CUATRO CRITERIOS MODALES (I2O2)
% Ejecutar despues de estabilidad_cuatro_criterios.m, sin limpiar workspace.
% No modifica las particiones ni las matrices de estabilidad.
% Planta discreta ZOH a T; muestras k=0,...,kf inclusive.
% Salidas de los bloques antes de actualizar sus estados; h se actualiza
% en la fase activa y se mantiene entre fases. Sin saturaciones.
% MATLAB R2016b+ y Control System Toolbox.

%% 1. Opciones
Tend_PT = 10;            % s; repetir con 10 para comprobar horizonte largo
figuras_PT = true;
exportar_PT = false;    % MAT, CSV para las tablas y comparacion Simulink
faseInicial_PT = 0;     % 0: primera etapa de la lista activa en k=0
assert(exist('resultados_IL','var')==1 && exist('tablaCriterios_IL','var')==1, ...
    'Ejecutar primero estabilidad_cuatro_criterios.m.');
assert(exist('Kd_IL','var')==1 && exist('Pd_IL','var')==1 && ...
    exist('Am_IL','var')==1 && exist('Bm_IL','var')==1 && ...
    exist('Cm_IL','var')==1 && exist('Dm_IL','var')==1 && exist('Ts_IL','var')==1, ...
    'Faltan matrices del analisis de estabilidad.');
assert(numel(resultados_IL)==height(tablaCriterios_IL),'Resultados incompatibles.');
assert(all(tablaCriterios_IL.EstableNominal),'Hay configuraciones nominales inestables.');
assert(abs(Kd_IL.Ts-Ts_IL)<1e-12 && abs(Pd_IL.Ts-Ts_IL)<1e-12,'Periodos incompatibles.');
assert(Tend_PT>0 && abs(Tend_PT/Ts_IL-round(Tend_PT/Ts_IL))<1e-9, ...
    'Tend debe ser multiplo entero de T.');
assert(isscalar(faseInicial_PT) && faseInicial_PT>=0 && faseInicial_PT==floor(faseInicial_PT));
t_PT=(0:round(Tend_PT/Ts_IL)).'*Ts_IL;
r_PT=ones(size(t_PT));
[Ap_PT,Bp_PT,Cp_PT,Dp_PT]=ssdata(Pd_IL);
assert(issiso(Pd_IL) && issiso(Kd_IL) && norm(Dp_PT,inf)<1e-12, ...
    'Se requiere planta SISO estrictamente propia.');
assert(isequal(size(Bm_IL),[size(Am_IL,1),1]) && size(Cm_IL,1)==1);
A=Am_IL; B=Bm_IL; C=Cm_IL; D=Dm_IL;
[Ako,Bko,Cko,Dko]=ssdata(Kd_IL);
[y0,u0,e0]=pt_uniforme(Ap_PT,Bp_PT,Cp_PT,Ako,Bko,Cko,Dko,1,r_PT);
JE_T_PT=sum(e0.^2); JU_T_PT=sum(u0.^2);
assert(JE_T_PT>0 && JU_T_PT>0,'Normalizadores SR nulos.');
% Referencia independiente adicional: lsim de lazo cerrado original.
Acl=[Ap_PT-Bp_PT*Dko*Cp_PT, Bp_PT*Cko; -Bko*Cp_PT,Ako];
Bcl=[Bp_PT*Dko;Bko]; Ccl=[Cp_PT,zeros(1,size(Ako,1)); -Dko*Cp_PT,Cko];
Dcl=[0;Dko];
z0=lsim(ss(Acl,Bcl,Ccl,Dcl,Ts_IL),r_PT,t_PT);
errSR_PT=max([pt_err(y0,z0(:,1)),pt_err(u0,z0(:,2))]);
assert(errSR_PT<1e-8,'Falla SR vs lsim.');

%% 2. Simular EXACTAMENTE las particiones del lifting
nconf=numel(resultados_IL); nT=numel(t_PT);
y_PT=zeros(nT,nconf); u_PT=y_PT; e_PT=y_PT;
errLift_PT=zeros(nconf,1); JE=zeros(nconf,1); JU=JE;
for id=1:nconf
    rr=resultados_IL(id);
    assert(rr.N==tablaCriterios_IL.N(id) && strcmp(rr.criterio,tablaCriterios_IL.Criterio{id}));
    [y,u,e,err]=pt_i2o2(Ap_PT,Bp_PT,Cp_PT,A,B,C,D,rr,r_PT,faseInicial_PT);
    y_PT(:,id)=y; u_PT(:,id)=u; e_PT(:,id)=e; errLift_PT(id)=err;
    JE(id)=sum(e.^2); JU(id)=sum(u.^2);
end
idSR=find(strcmp(tablaCriterios_IL.Criterio,'SR'));
assert(isscalar(idSR),'Se esperaba una sola referencia SR.');
errModal_PT=max([pt_err(y_PT(:,idSR),y0),pt_err(u_PT(:,idSR),u0)]);
assert(errModal_PT<1e-8,'Falla SR modal frente a SR original.');
assert(max(errLift_PT)<1e-8,'Falla recurrencia vs matrices de fase.');
assert(all(isfinite(JE)) && all(isfinite(JU)),'Resultados no finitos.');
% Indices Eq. (13)-(15) del manuscrito: suma sin multiplicar por T.
tablaPrestaciones_PT=tablaCriterios_IL(:,{'ID','Criterio','N','Rapidos','Lentos','nFast','nMedio','nMax'});
tablaPrestaciones_PT.JE=JE; tablaPrestaciones_PT.JU=JU;
tablaPrestaciones_PT.JErel=JE/JE_T_PT; tablaPrestaciones_PT.JUrel=JU/JU_T_PT;
tablaPrestaciones_PT.J=(tablaPrestaciones_PT.JErel+tablaPrestaciones_PT.JUrel)/2;
tablaPrestaciones_PT.ErrorLifting=errLift_PT;

%% 3. Reg_NT: todo el regulador a NT, salida mantenida entre muestras
% Rediscretizacion exacta ZOH de Kd a NT; equivalente a c2d(K,NT,'zoh')
% si Kd se obtuvo mediante ZOH. La planta sigue evolucionando a T.
Ns_PT=unique(tablaCriterios_IL.N(tablaCriterios_IL.N>1));
nN=numel(Ns_PT); yNT_PT=zeros(nT,nN); uNT_PT=yNT_PT; eNT_PT=yNT_PT;
JENT=zeros(nN,1); JUNT=JENT; rhoNT=JENT;
for i=1:nN
    N=Ns_PT(i);
    [AKN,BKN]=pt_zoh(Ako,Bko,N);
    [APN,BPN]=pt_zoh(Ap_PT,Bp_PT,N);
    rhoNT(i)=max(abs(eig([APN-BPN*Dko*Cp_PT,BPN*Cko;-BKN*Cp_PT,AKN])));
    [y,u,e]=pt_uniforme(Ap_PT,Bp_PT,Cp_PT,AKN,BKN,Cko,Dko,N,r_PT);
    yNT_PT(:,i)=y; uNT_PT(:,i)=u; eNT_PT(:,i)=e;
    JENT(i)=sum(e.^2); JUNT(i)=sum(u.^2);
end
assert(all(isfinite(JENT)) && all(isfinite(JUNT)),'Reg_NT: resultados no finitos.');
tablaRegNT_PT=table(Ns_PT,JENT,JUNT,JENT/JE_T_PT,JUNT/JU_T_PT, ...
    (JENT/JE_T_PT+JUNT/JU_T_PT)/2,rhoNT,rhoNT<1, ...
    'VariableNames',{'N','JE','JU','JErel','JUrel','J','rhoNT','Estable'});
if any(~tablaRegNT_PT.Estable), warning('Algun Reg_NT es inestable; J solo describe el horizonte finito.'); end

%% 4. Tablas comparativas, filas N y columnas criterios
nombres_PT={'Modal speed','Static gain','CB coupling','Hankel HSV'};
cols_PT={'N','Velocidad','Ganancia','CB','HSV','RegNT'};
JErelMat=zeros(nN,4); JUrelMat=JErelMat; JMat=JErelMat;
for i=1:nN
    for c=1:4
        ids=find(tablaPrestaciones_PT.N==Ns_PT(i) & strcmp(tablaPrestaciones_PT.Criterio,nombres_PT{c}));
        assert(isscalar(ids),'Falta una configuracion o existe un duplicado.');
        JErelMat(i,c)=tablaPrestaciones_PT.JErel(ids);
        JUrelMat(i,c)=tablaPrestaciones_PT.JUrel(ids);
        JMat(i,c)=tablaPrestaciones_PT.J(ids);
    end
end
tablaJE_PT=array2table([Ns_PT,JErelMat,tablaRegNT_PT.JErel],'VariableNames',cols_PT);
tablaJU_PT=array2table([Ns_PT,JUrelMat,tablaRegNT_PT.JUrel],'VariableNames',cols_PT);
tablaJ_PT=array2table([Ns_PT,JMat,tablaRegNT_PT.J],'VariableNames',cols_PT);
fprintf('\n--- PRESTACIONES NOMINALES, T=%.6g, horizonte=%.6g s, %d muestras ---\n',Ts_IL,Tend_PT,nT);
fprintf('JE_T=%.15g; JU_T=%.15g\n',JE_T_PT,JU_T_PT);
fprintf('Error SR original vs lsim = %.3e\n',errSR_PT);
fprintf('Error SR modal vs original = %.3e\n',errModal_PT);
fprintf('Max. error recurrencias vs lifting forzado = %.3e\n',max(errLift_PT));
disp(tablaPrestaciones_PT); disp(tablaRegNT_PT);
fprintf('\n--- JE/JE_T ---\n'); disp(tablaJE_PT);
fprintf('\n--- JU/JU_T ---\n'); disp(tablaJU_PT);
fprintf('\n--- J ---\n'); disp(tablaJ_PT);

%% 5. Figuras de respuestas (SR, RegNT y cuatro criterios)
if figuras_PT
    for i=1:nN
        figure('Name',sprintf('Temporal performance N=%d',Ns_PT(i)));
        ids=zeros(1,4);
        for c=1:4, ids(c)=find(tablaPrestaciones_PT.N==Ns_PT(i) & strcmp(tablaPrestaciones_PT.Criterio,nombres_PT{c})); end
        subplot(2,1,1); hold on; grid on;
        plot(t_PT,r_PT,':','DisplayName','Reference');
        plot(t_PT,y0,'k-','LineWidth',1.5,'DisplayName','RegT');
        plot(t_PT,yNT_PT(:,i),'k--','DisplayName','RegNT');
        for c=1:4, plot(t_PT,y_PT(:,ids(c)),'DisplayName',nombres_PT{c}); end
        ylabel('Yaw rate (rad/s)'); xlabel('Time (s)'); legend('Location','best');
        title(sprintf('N=%d',Ns_PT(i)));
        subplot(2,1,2); hold on; grid on;
        stairs(t_PT,u0,'k-','LineWidth',1.5,'DisplayName','RegT');
        stairs(t_PT,uNT_PT(:,i),'k--','DisplayName','RegNT');
        for c=1:4, stairs(t_PT,u_PT(:,ids(c)),'DisplayName',nombres_PT{c}); end
        ylabel('Steering angle (rad)'); xlabel('Time (s)'); legend('Location','best');
    end
    figure('Name','Normalized combined performance index'); hold on; grid on;
    plot(Ns_PT,JMat,'o-','LineWidth',1.2);
    plot(Ns_PT,tablaRegNT_PT.J,'k--o'); plot(Ns_PT,ones(nN,1),'k:');
    xlabel('Interlacing factor N'); ylabel('J'); legend([nombres_PT,{'RegNT','RegT'}],'Location','best');
end

%% 6. Exportacion opcional; conservar junto al fichero de estabilidad
if exportar_PT
    tag=sprintf('%gs_fase%d',Tend_PT,faseInicial_PT); tag=strrep(tag,'.','p');
    writetable(tablaPrestaciones_PT,['prestaciones_' tag '.csv']);
    writetable(tablaRegNT_PT,['regNT_' tag '.csv']);
    writetable(tablaJE_PT,['JE_' tag '.csv']); writetable(tablaJU_PT,['JU_' tag '.csv']);
    writetable(tablaJ_PT,['J_' tag '.csv']);
    save(['prestaciones_' tag '.mat'],'t_PT','r_PT','y_PT','u_PT','e_PT','yNT_PT','uNT_PT','eNT_PT', ...
        'tablaPrestaciones_PT','tablaRegNT_PT','tablaJE_PT','tablaJU_PT','tablaJ_PT', ...
        'JE_T_PT','JU_T_PT','errSR_PT','errModal_PT','errLift_PT','Ns_PT','faseInicial_PT','Ts_IL');
end

%% FUNCIONES LOCALES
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
