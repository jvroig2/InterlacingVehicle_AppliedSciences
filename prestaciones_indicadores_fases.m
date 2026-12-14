%% INDICADORES TEMPORALES Y SENSIBILIDAD A LA FASE INICIAL (I2O2)
% Complemento de prestaciones_cuatro_criterios.m; no modifica sus resultados.
% Ejecutar despues de estabilidad_cuatro_criterios y prestaciones_cuatro_criterios
% con Tend_PT=10 y faseInicial_PT=0, sin limpiar el workspace.
% Cada fase f=0,...,N-1: escalon en t=0 y etapa f+1 activa en esa muestra.
% No se permutan arbitrariamente los bloques: solo se desplaza el reloj.
% MATLAB R2016b+ y Control System Toolbox. Sin saturaciones.

%% 1. Opciones y comprobaciones
Tend_IF=10;                     % horizonte comun en segundos
ventanaFinal_IF=1;              % ventana de diagnostico final (s)
figuras_IF=true;
exportar_IF=false;              % CSV y MAT en el directorio de trabajo
if_IFtol=1e-8;
if_IFrequired={'resultados_IL','tablaCriterios_IL','Kd_IL','Pd_IL', ...
    'Am_IL','Bm_IL','Cm_IL','Dm_IL','Ts_IL','tablaPrestaciones_PT', ...
    'tablaRegNT_PT','t_PT','r_PT','y_PT','u_PT','e_PT','faseInicial_PT', ...
    'JE_T_PT','JU_T_PT','yNT_PT','uNT_PT','eNT_PT','Ns_PT'};
for if_IFi=1:numel(if_IFrequired)
    assert(exist(if_IFrequired{if_IFi},'var')==1, ...
        'Falta %s. Ejecutar los scripts previos.',if_IFrequired{if_IFi});
end
assert(Tend_IF>ventanaFinal_IF && ventanaFinal_IF>0);
assert(abs(Tend_IF/Ts_IL-round(Tend_IF/Ts_IL))<1e-9);
assert(abs(ventanaFinal_IF/Ts_IL-round(ventanaFinal_IF/Ts_IL))<1e-9);
assert(isscalar(faseInicial_PT) && faseInicial_PT==0, ...
    'Repetir prestaciones_cuatro_criterios con faseInicial_PT=0.');
t_IF=(0:round(Tend_IF/Ts_IL)).'*Ts_IL;
r_IF=ones(size(t_IF));
assert(numel(t_PT)==numel(t_IF) && max(abs(t_PT(:)-t_IF))<if_IFtol, ...
    'Repetir prestaciones_cuatro_criterios con Tend_PT=10.');
assert(numel(r_PT)==numel(r_IF) && max(abs(r_PT(:)-r_IF))<if_IFtol, ...
    'Se requiere escalon unitario en t=0.');
assert(abs(Kd_IL.Ts-Ts_IL)<1e-12 && abs(Pd_IL.Ts-Ts_IL)<1e-12);
assert(issiso(Pd_IL) && issiso(Kd_IL));
[Ap_IF,Bp_IF,Cp_IF,Dp_IF]=ssdata(Pd_IL);
[Ako_IF,Bko_IF,Cko_IF,Dko_IF]=ssdata(Kd_IL);
assert(norm(Dp_IF,inf)<1e-12,'Se requiere planta estrictamente propia.');
assert(all(tablaCriterios_IL.EstableNominal),'Hay configuraciones nominales inestables.');
assert(numel(resultados_IL)==height(tablaCriterios_IL));
assert(isequal(tablaPrestaciones_PT.ID,tablaCriterios_IL.ID) && ...
    isequal(tablaPrestaciones_PT.N,tablaCriterios_IL.N) && ...
    isequal(tablaPrestaciones_PT.Lentos,tablaCriterios_IL.Lentos) && ...
    isequal(tablaPrestaciones_PT.Criterio,tablaCriterios_IL.Criterio), ...
    'Las particiones temporales no corresponden al lifting actual.');
assert(isequal(size(y_PT),[numel(t_IF),numel(resultados_IL)]) && ...
    isequal(size(u_PT),size(y_PT)) && isequal(size(e_PT),size(y_PT)));

%% 2. Referencia SR independiente y equilibrio teorico
[ySR_IF,uSR_IF,eSR_IF]=pt_uniforme(Ap_IF,Bp_IF,Cp_IF, ...
    Ako_IF,Bko_IF,Cko_IF,Dko_IF,1,r_IF);
JE_T_IF=sum(eSR_IF.^2); JU_T_IF=sum(uSR_IF.^2);
assert(JE_T_IF>0 && JU_T_IF>0);
assert(max(pt_err(JE_T_IF,JE_T_PT),pt_err(JU_T_IF,JU_T_PT))<if_IFtol, ...
    'No se recuperan los normalizadores del experimento anterior.');
Acl_IF=[Ap_IF-Bp_IF*Dko_IF*Cp_IF,Bp_IF*Cko_IF;-Bko_IF*Cp_IF,Ako_IF];
Bcl_IF=[Bp_IF*Dko_IF;Bko_IF];
assert(max(abs(eig(Acl_IF)))<1,'SR inestable.');
xss_IF=(eye(size(Acl_IF))-Acl_IF)\Bcl_IF;
yss_IF=Cp_IF*xss_IF(1:size(Ap_IF,1));
ess_IF=1-yss_IF;
uss_IF=Cko_IF*xss_IF(size(Ap_IF,1)+1:end)+Dko_IF*ess_IF;
essDC_IF=1/(1+dcgain(Pd_IL)*dcgain(Kd_IL));
assert(pt_err(ess_IF,essDC_IF)<if_IFtol,'Equilibrio SR y ganancia DC no coinciden.');
fprintf('\n--- EQUILIBRIO TEORICO SR (referencia unitaria) ---\n');
fprintf('y_ss=%.12g; e_ss=%.12g; u_ss=%.12g rad\n',yss_IF,ess_IF,uss_IF);

%% 3. Indicadores por fase: SR + todos los interlaced
% t10/t90 respecto a referencia unitaria, no respecto al valor final medido.
% ts2/ts1: primera muestra tras la ultima salida de la banda de referencia.
% NaN: no se alcanza el umbral/banda antes de finalizar. Establecimiento
% observado en horizonte finito; no certifica el comportamiento futuro.
metNames_IF={'t10_s','t90_s','tr10_90_s','ts2pct_s','ts1pct_s', ...
    'Sobreoscilacion_pct','eFinal','eMedioFinal','eAbsMaxFinal', ...
    'yPicoPicoFinal','uPicoPicoFinal','uAbsMax','yFinal', ...
    'uFinal','ErrorEquilibrioMaxFinal'};
nm_IF=numel(metNames_IF);
nrows_IF=sum([resultados_IL.N]);
id_IF=zeros(nrows_IF,1); N_IF=id_IF; fase_IF=id_IF;
crit_IF=cell(nrows_IF,1); etapa_IF=crit_IF;
JE_IF=id_IF; JU_IF=id_IF; errLift_IF=id_IF; rho_IF=id_IF;
met_IF=nan(nrows_IF,nm_IF);
yFases_IF=zeros(numel(t_IF),nrows_IF); uFases_IF=yFases_IF; eFases_IF=yFases_IF;
row_IF=0; errorFase0_IF=0; errorRho_IF=0;
for ic_IF=1:numel(resultados_IL)
    rr_IF=resultados_IL(ic_IF);
    assert(rr_IF.N==tablaCriterios_IL.N(ic_IF) && ...
        strcmp(rr_IF.criterio,tablaCriterios_IL.Criterio{ic_IF}));
    for f_IF=0:rr_IF.N-1
        row_IF=row_IF+1;
        [yy_IF,uu_IF,ee_IF,err_IF]=pt_i2o2(Ap_IF,Bp_IF,Cp_IF, ...
            Am_IL,Bm_IL,Cm_IL,Dm_IL,rr_IF,r_IF,f_IF);
        assert(all(isfinite([yy_IF;uu_IF;ee_IF])),'Respuesta no finita.');
        id_IF(row_IF)=tablaCriterios_IL.ID(ic_IF); N_IF(row_IF)=rr_IF.N;
        crit_IF{row_IF}=rr_IF.criterio; fase_IF(row_IF)=f_IF;
        if isempty(rr_IF.bloquesLentos)
            etapa_IF{row_IF}='SR';
        else
            etapa_IF{row_IF}=sprintf('S%d',rr_IF.bloquesLentos(f_IF+1));
        end
        yFases_IF(:,row_IF)=yy_IF; uFases_IF(:,row_IF)=uu_IF; eFases_IF(:,row_IF)=ee_IF;
        JE_IF(row_IF)=sum(ee_IF.^2); JU_IF(row_IF)=sum(uu_IF.^2);
        errLift_IF(row_IF)=err_IF;
        met_IF(row_IF,:)=if_metrics(t_IF,yy_IF,uu_IF,ee_IF,yss_IF,ventanaFinal_IF,Ts_IL);
        % Cambiar fase equivale a una permutacion ciclica del producto F.
        Phi_IF=eye(size(rr_IF.Phi));
        for k_IF=0:rr_IF.N-1
            Phi_IF=rr_IF.F{mod(k_IF+f_IF,rr_IF.N)+1}*Phi_IF;
        end
        rho_IF(row_IF)=max(abs(eig(Phi_IF)));
        errorRho_IF=max(errorRho_IF,abs(rho_IF(row_IF)-max(abs(eig(rr_IF.Phi)))));
        if f_IF==0
            errorFase0_IF=max([errorFase0_IF,pt_err(yy_IF,y_PT(:,ic_IF)), ...
                pt_err(uu_IF,u_PT(:,ic_IF)),pt_err(ee_IF,e_PT(:,ic_IF))]);
        end
    end
end
assert(row_IF==nrows_IF);
assert(max(errLift_IF)<if_IFtol,'Falla recurrencias vs lifting forzado.');
assert(errorFase0_IF<if_IFtol,'Falla recuperacion de fase 0.');
assert(errorRho_IF<if_IFtol && all(rho_IF<1),'Revisar invariancia del radio espectral.');
JEr_IF=JE_IF/JE_T_IF; JUr_IF=JU_IF/JU_T_IF; J_IF=(JEr_IF+JUr_IF)/2;
tablaFases_IF=table(id_IF,crit_IF,N_IF,fase_IF,etapa_IF,JE_IF,JU_IF,JEr_IF,JUr_IF,J_IF, ...
    rho_IF,errLift_IF,'VariableNames',{'ID','Criterio','N','Fase','PrimeraEtapa', ...
    'JE','JU','JErel','JUrel','J','rhoPhi','ErrorLifting'});
tablaFases_IF=[tablaFases_IF,array2table(met_IF,'VariableNames',metNames_IF)];

%% 4. Indicadores nominales fase 0 (incluye RegNT como referencia)
% RegNT se evalua con el reloj original: primer calculo en t=0.
tablaTemporal_IF=tablaFases_IF(tablaFases_IF.Fase==0,:);
nNT_IF=numel(Ns_PT);
assert(isequal(size(yNT_PT),[numel(t_IF),nNT_IF]) && ...
    isequal(size(uNT_PT),size(yNT_PT)) && isequal(size(eNT_PT),size(yNT_PT)));
assert(isequal(tablaRegNT_PT.N(:),Ns_PT(:)));
metNT_IF=nan(nNT_IF,nm_IF); errNT_IF=0;
for i_IF=1:nNT_IF
    nn_IF=Ns_PT(i_IF);
    [akn_IF,bkn_IF]=pt_zoh(Ako_IF,Bko_IF,nn_IF);
    [yn_IF,un_IF,en_IF]=pt_uniforme(Ap_IF,Bp_IF,Cp_IF,akn_IF,bkn_IF,Cko_IF,Dko_IF,nn_IF,r_IF);
    errNT_IF=max([errNT_IF,pt_err(yn_IF,yNT_PT(:,i_IF)), ...
        pt_err(un_IF,uNT_PT(:,i_IF)),pt_err(en_IF,eNT_PT(:,i_IF))]);
    metNT_IF(i_IF,:)=if_metrics(t_IF,yn_IF,un_IF,en_IF,yss_IF,ventanaFinal_IF,Ts_IL);
end
assert(errNT_IF<if_IFtol,'No se recuperan las respuestas RegNT.');
% ID negativo para distinguir RegNT de las configuraciones interlaced.
nt_IF=tablaRegNT_PT;
ntbase_IF=table(-nt_IF.N,repmat({'RegNT'},nNT_IF,1),nt_IF.N,zeros(nNT_IF,1), ...
    repmat({'Todos'},nNT_IF,1),nt_IF.JE,nt_IF.JU,nt_IF.JErel,nt_IF.JUrel,nt_IF.J, ...
    nt_IF.rhoNT,nan(nNT_IF,1),'VariableNames',tablaFases_IF.Properties.VariableNames(1:12));
tablaTemporal_IF=[tablaTemporal_IF;[ntbase_IF,array2table(metNT_IF,'VariableNames',metNames_IF)]];
% NaN ErrorLifting para RegNT: no procede la comparacion con lifting I2O2.

%% 5. Resumen por configuracion: efecto de fase inicial
nconf_IF=numel(resultados_IL);
summary_IF=nan(nconf_IF,15); bestBlock_IF=cell(nconf_IF,1); worstBlock_IF=bestBlock_IF;
for ic_IF=1:nconf_IF
    rows_IF=find(tablaFases_IF.ID==tablaCriterios_IL.ID(ic_IF));
    v_IF=tablaFases_IF.J(rows_IF);
    [jmin_IF,imin_IF]=min(v_IF); [jmax_IF,imax_IF]=max(v_IF);
    i0_IF=rows_IF(tablaFases_IF.Fase(rows_IF)==0);
    jjmin_IF=rows_IF(imin_IF); jjmax_IF=rows_IF(imax_IF);
    jev_IF=tablaFases_IF.JErel(rows_IF); juv_IF=tablaFases_IF.JUrel(rows_IF);
    ts_IF=tablaFases_IF.ts2pct_s(rows_IF);
    % Si alguna fase no se establece, no ocultar el fallo con omitnan.
    if any(isnan(ts_IF)), tsmax_IF=NaN; else, tsmax_IF=max(ts_IF); end
    summary_IF(ic_IF,:)=[tablaFases_IF.J(i0_IF),jmin_IF,mean(v_IF),jmax_IF, ...
        100*(jmax_IF-jmin_IF),tablaFases_IF.Fase(jjmin_IF),tablaFases_IF.Fase(jjmax_IF), ...
        min(jev_IF),max(jev_IF),min(juv_IF),max(juv_IF),tsmax_IF,sum(isnan(ts_IF)), ...
        max(tablaFases_IF.eAbsMaxFinal(rows_IF)),max(tablaFases_IF.yPicoPicoFinal(rows_IF))];
    bestBlock_IF{ic_IF}=tablaFases_IF.PrimeraEtapa{jjmin_IF};
    worstBlock_IF{ic_IF}=tablaFases_IF.PrimeraEtapa{jjmax_IF};
end
summaryNames_IF={'Jfase0','Jmin','Jmedio','Jmax','RangoJ_pp','FaseMejor','FasePeor', ...
    'JErelMin','JErelMax','JUrelMin','JUrelMax','ts2Max_s','FasesSinEstablecer2pct', ...
    'eAbsMaxFinalPeor','yPicoPicoFinalPeor'};
tablaResumenFases_IF=[tablaCriterios_IL(:,{'ID','Criterio','N','Rapidos','Lentos','nMedio'}), ...
    array2table(summary_IF,'VariableNames',summaryNames_IF), ...
    table(bestBlock_IF,worstBlock_IF,'VariableNames',{'EtapaMejor','EtapaPeor'})];
tablaN8_IF=tablaResumenFases_IF(tablaResumenFases_IF.N==8,:);
fprintf('\n--- VALIDACIONES ---\n');
fprintf('Recuperacion fase 0: %.3e; RegNT: %.3e\n',errorFase0_IF,errNT_IF);
fprintf('Max. error lifting forzado: %.3e\n',max(errLift_IF));
fprintf('Max. diferencia rho(Phi) por fase inicial: %.3e\n',errorRho_IF);
fprintf('\n--- INDICADORES TEMPORALES (fase 0 y RegNT) ---\n');
disp(tablaTemporal_IF(:,{'ID','Criterio','N','tr10_90_s','ts2pct_s','ts1pct_s', ...
    'Sobreoscilacion_pct','eFinal','eMedioFinal','eAbsMaxFinal','yPicoPicoFinal', ...
    'uPicoPicoFinal','uAbsMax'}));
fprintf('\n--- RESUMEN DE LAS %d SIMULACIONES DE FASE (incluye SR) ---\n',nrows_IF);
disp(tablaResumenFases_IF(:,{'ID','Criterio','N','Jfase0','Jmin','Jmedio','Jmax', ...
    'RangoJ_pp','FaseMejor','FasePeor','EtapaMejor','EtapaPeor','FasesSinEstablecer2pct'}));
fprintf('\n--- DETALLE N=8 ---\n');
disp(tablaN8_IF);

%% 6. Figuras de sensibilidad a fase inicial y respuesta final
if figuras_IF
    for nplot_IF=[7 8]
        if ~any(N_IF==nplot_IF), continue; end
        figure('Name',sprintf('Initial phase N=%d',nplot_IF));
        subplot(2,1,1); hold on; grid on;
        subplot(2,1,2); hold on; grid on;
        for ic_IF=find(tablaResumenFases_IF.N==nplot_IF).'
            ii_IF=find(id_IF==tablaResumenFases_IF.ID(ic_IF));
            [ff_IF,ix_IF]=sort(fase_IF(ii_IF)); ii_IF=ii_IF(ix_IF);
            label_IF=tablaResumenFases_IF.Criterio{ic_IF};
            subplot(2,1,1); plot(ff_IF,100*(J_IF(ii_IF)-1),'o-','DisplayName',label_IF);
            subplot(2,1,2); plot(ff_IF,100*(JEr_IF(ii_IF)-1),'o-','DisplayName',label_IF);
        end
        subplot(2,1,1); xlabel('Initial phase'); ylabel('100(J-1) (%)');
        title(sprintf('Initial phase, N=%d',nplot_IF)); legend('Location','best');
        subplot(2,1,2); xlabel('Initial phase'); ylabel('100(J_E/J_{E,T}-1) (%)');
        legend('Location','best');
    end
    % Fase 0 y peor fase J de cada criterio N8: zoom de los primeros dos segundos.
    if any(N_IF==8)
        figure('Name','N=8: phase zero vs worst J phase');
        subplot(2,1,1); hold on; grid on; plot(t_IF,ySR_IF,'k','DisplayName','RegT');
        subplot(2,1,2); hold on; grid on; stairs(t_IF,uSR_IF,'k','DisplayName','RegT');
        for ic_IF=find(tablaResumenFases_IF.N==8).'
            r0_IF=find(id_IF==tablaResumenFases_IF.ID(ic_IF) & fase_IF==0);
            rw_IF=find(id_IF==tablaResumenFases_IF.ID(ic_IF) & ...
                fase_IF==tablaResumenFases_IF.FasePeor(ic_IF));
            label_IF=tablaResumenFases_IF.Criterio{ic_IF};
            subplot(2,1,1); hp_IF=plot(t_IF,yFases_IF(:,r0_IF),'-','DisplayName',[label_IF ' f=0']);
            if rw_IF~=r0_IF, plot(t_IF,yFases_IF(:,rw_IF),'--','Color',hp_IF.Color, ...
                    'DisplayName',sprintf('%s f=%d',label_IF,fase_IF(rw_IF))); end
            subplot(2,1,2); hp_IF=stairs(t_IF,uFases_IF(:,r0_IF),'-','DisplayName',[label_IF ' f=0']);
            if rw_IF~=r0_IF, stairs(t_IF,uFases_IF(:,rw_IF),'--','Color',hp_IF.Color, ...
                    'DisplayName',sprintf('%s f=%d',label_IF,fase_IF(rw_IF))); end
        end
        subplot(2,1,1); xlim([0 min(2,Tend_IF)]); ylabel('Yaw rate (rad/s)'); legend('Location','best');
        subplot(2,1,2); xlim([0 min(2,Tend_IF)]); ylabel('Steering (rad)'); xlabel('Time (s)'); legend('Location','best');
    end
end

%% 7. Guardar resultados opcionalmente
if exportar_IF
    writetable(tablaTemporal_IF,'indicadores_temporales_10s.csv');
    writetable(tablaFases_IF,'prestaciones_todas_fases.csv');
    writetable(tablaResumenFases_IF,'resumen_fases.csv');
    save('prestaciones_indicadores_fases.mat','tablaTemporal_IF','tablaFases_IF', ...
        'tablaResumenFases_IF','tablaN8_IF','t_IF','r_IF','yFases_IF','uFases_IF','eFases_IF', ...
        'JE_T_IF','JU_T_IF','yss_IF','ess_IF','uss_IF','errorFase0_IF','errorRho_IF','errNT_IF', ...
        'Ts_IL','Tend_IF','ventanaFinal_IF');
end

%% FUNCIONES LOCALES: indicadores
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
