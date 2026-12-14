%% COSTE ARITMETICO DE LAS IMPLEMENTACIONES MODALES SR E I2O2
% Ejecutar despues de estabilidad_cuatro_criterios.m; no limpia workspace.
% MATLAB R2016b+. No requiere toolbox adicional para el recuento.
% Modelo de coste: multiplicacion real y suma/resta real, por separado.
% Se ejecutan bloques densos 1x1 o 2x2, nunca una matriz global densa.
% D=0. Coeficientes de rediscretizacion calculados OFFLINE.
% Sin optimizar coeficientes individuales 0, +/-1 ni simetrias especiales.
% Los bloques lentos conservan su salida; los rapidos no necesitan memoria
% de salida persistente. Se suman las 9 contribuciones en cada periodo.
% No se cuentan indices, ramas, lecturas/escrituras, ni tiempo de CPU.
% RegNT se incluye con la MISMA realizacion modal; solo actualiza en k mod N=0.
% El coste del error e=r-y se informa aparte (una resta si hay actualizacion).

%% Opciones
figuras_CA = true;
exportar_CA = false;
tol_CA = 1e-8;
assert(exist('Am_IL','var')==1 && exist('Bm_IL','var')==1 && ...
    exist('Cm_IL','var')==1 && exist('Dm_IL','var')==1 && ...
    exist('bloques_IL','var')==1 && exist('resultados_IL','var')==1 && ...
    exist('tablaCriterios_IL','var')==1 && exist('Ts_IL','var')==1, ...
    'Ejecutar primero estabilidad_cuatro_criterios.m.');
[tablaCoste_CA,tablaCosteRegNT_CA,tablaCosteBloques_CA,tablaCosteFases_CA, ...
    validacion_CA,datos_CA] = ca_run(Am_IL,Bm_IL,Cm_IL,Dm_IL,bloques_IL, ...
    resultados_IL,tablaCriterios_IL,Ts_IL,tol_CA);
format long g
fprintf('\n--- COSTE POR BLOQUE (ACTUALIZACION Y SALIDA) ---\n'); disp(tablaCosteBloques_CA);
fprintf('\n--- COSTE SR E INTERLACING ---\n'); disp(tablaCoste_CA);
fprintf('\n--- COSTE REGNT (MISMA REALIZACION MODAL) ---\n'); disp(tablaCosteRegNT_CA);
fprintf('\n--- VALIDACIONES ---\n'); disp(validacion_CA);
if figuras_CA
    ca_figures(tablaCoste_CA,tablaCosteRegNT_CA);
end
if exportar_CA
    writetable(tablaCoste_CA,'coste_interlacing.csv');
    writetable(tablaCosteRegNT_CA,'coste_RegNT_modal.csv');
    writetable(tablaCosteBloques_CA,'coste_bloques.csv');
    writetable(tablaCosteFases_CA,'coste_fases.csv');
    save('coste_computacional_resultados.mat','tablaCoste_CA','tablaCosteRegNT_CA', ...
        'tablaCosteBloques_CA','tablaCosteFases_CA','validacion_CA','datos_CA');
end

%% Funciones locales
function [TC,TNT,TB,TF,V,details]=ca_run(A,B,C,D,blocks,R,meta,T,tol)
A=full(A); B=full(B); C=full(C);
n=size(A,1); nb=numel(blocks); nc=numel(R);
assert(isreal(A)&&isreal(B)&&isreal(C)&&all(isfinite([A(:);B(:);C(:)])));
assert(isequal(size(A),[n n]) && isequal(size(B),[n 1]) && isequal(size(C),[1 n]));
assert(isscalar(D)&&D==0,'Este recuento requiere D exactamente cero.');
assert(T>0 && nc==height(meta) && nb==9 && n==11,'Configuracion no esperada.');
idx={blocks.idx}; idx=cellfun(@(v)v(:).',idx,'UniformOutput',false);
assert(isequal(sort([idx{:}]),1:n),'Indices modales incorrectos.');
d=cellfun(@numel,idx).'; assert(sum(d==1)==7 && sum(d==2)==2);
Ab=zeros(n); for b=1:nb, ii=idx{b}; Ab(ii,ii)=A(ii,ii); end
assert(isequal(A,Ab),'Se requiere A exactamente bloque diagonal.');
% Recuento de cada bloque: producto por fila de [A B] y salida C*x.
Mu=d.^2+d; Au=d.^2; My=d; Ay=d-1; M=Mu+My; S=Au+Ay;
TB=table((1:nb).',d,Mu,Au,My,Ay,M,S,M+S, ...
    'VariableNames',{'Bloque','Orden','MultEstado','SumEstado','MultSalida', ...
    'SumSalida','MultTotal','SumTotal','OpsTotal'});
Mref=sum(M); Sref=sum(S)+nb-1; Oref=Mref+Sref;
assert(Mref==37 && Sref==25 && Oref==62);
assert(sum(strcmp(meta.Criterio,'SR'))==1);
ns=unique(meta.N(meta.N>1)); ns=ns(:);
TF=table(); details=struct([]); rec=nan(nc+numel(ns),17);
err=0; errState=0; errCount=0; errOrder=0; numSteps=0; numPhases=0;
for c=1:nc+numel(ns)
    isNT=c>nc;
    if isNT
        N=ns(c-nc); id=-N; name='RegNT'; slow=[]; fast=1:nb;
        active=cell(1,N); active{1}=1:nb;
    else
        rr=R(c); N=rr.N; id=meta.ID(c); name=meta.Criterio{c};
        slow=rr.bloquesLentos(:).'; fast=rr.bloquesRapidos(:).';
        assert(N==meta.N(c) && strcmp(name,rr.criterio));
        assert(isequal(sort([fast slow]),1:nb));
        assert(numel(slow)==N || (isempty(slow)&&N==1));
        assert(isequal(rr.fases(:).',0:numel(slow)-1));
        for b=1:numel(slow)
            assert(isequal(rr.slowGroups{b}(:).',idx{slow(b)}));
        end
        active=cell(1,N);
        for j=1:N
            active{j}=fast;
            if ~isempty(slow), active{j}=[fast slow(j)]; end
        end
    end
    % Rediscretizacion de cada bloque lento (o todos para RegNT).
    AA=cell(1,nb); BB=AA; CC=AA;
    for b=1:nb
        ii=idx{b}; a=A(ii,ii); v=B(ii); CC{b}=C(ii);
        rate=1; if isNT || ismember(b,slow), rate=N; end
        [AA{b},BB{b}]=ca_zoh(a,v,rate);
    end
    % Recuento analitico por fase, incluida la suma de las salidas.
    mp=zeros(N,1); sp=mp; xp=mp; ep=mp; hp=mp;
    for j=1:N
        ac=active{j}; xp(j)=sum(d(ac)); ep(j)=~isempty(ac);
        mp(j)=sum(M(ac)); sp(j)=sum(S(ac));
        if ~isNT || j==1, sp(j)=sp(j)+nb-1; end
        if isNT, hp(j)=double(j==1); else, hp(j)=double(~isempty(slow)); end
        % hp cuenta escrituras en memoria persistente de salida (no RAM fisica).
    end
    % Validacion instrumental con operaciones escalares contadas al ejecutarse.
    % Las contribuciones hfast son temporales; solo hslow son persistentes.
    % Se compara con recurrencia vectorial independiente de los contadores.
    x=zeros(n,1); x0=x; h=zeros(nb,1); h0=zeros(numel(slow),1);
    held=0; held0=0; xslow=[idx{slow}]; if isempty(slow), xslow=[]; end
    if ~isNT
        fi=setdiff(1:n,xslow,'stable');
    else
        [Af,Bf]=ca_zoh(A,B,N);
    end
    for k=0:5*N-1
        j=mod(k,N)+1; e=sin(0.31*k)+0.4*cos(0.17*k)+0.1;
        mm=0; ss=0;
        for b=active{j}
            ii=idx{b}; old=x(ii);
            [h(b),m1,s1]=ca_dot(CC{b},old); mm=mm+m1; ss=ss+s1;
            for i=1:numel(ii)
                [x(ii(i)),m1,s1]=ca_dot([AA{b}(i,:) BB{b}(i)],[old;e]);
                mm=mm+m1; ss=ss+s1;
            end
        end
        if ~isNT || j==1
            held=h(1);
            for b=2:nb, held=held+h(b); ss=ss+1; end
        end
        % Referencia vectorial: misma convencion I2O2 que pt_i2o2.
        if isNT
            if j==1, held0=C*x0; x0=Af*x0+Bf*e; end
        else
            if ~isempty(slow)
                b=slow(j); ii=idx{b};
                h0(j)=C(ii)*x0(ii); x0(ii)=AA{b}*x0(ii)+BB{b}*e;
            end
            held0=C(fi)*x0(fi)+sum(h0);
            x0(fi)=A(fi,fi)*x0(fi)+B(fi)*e;
        end
        err=max(err,abs(held-held0)/max([1 abs(held) abs(held0)]));
        errState=max(errState,norm(x-x0,inf)/max([1 norm(x,inf) norm(x0,inf)]));
        errCount=max([errCount abs(mm-mp(j)) abs(ss-sp(j))]);
        numSteps=numSteps+1;
    end
    if ~isNT
        errOrder=max([errOrder abs(mean(xp)-meta.nMedio(c)) abs(max(xp)-meta.nMax(c))]);
    end
    numPhases=numPhases+N;
    op=mp+sp; persistentOut=numel(slow); if isNT, persistentOut=1; end
    % Agrupacion algebraica MAC: una multiplicacion + una suma dentro
    % de cada producto escalar, sin suponer instrucciones FMA del procesador.
    sumComb=(nb-1)*ones(N,1);
    if isNT, sumComb(2:end)=0; end
    mac=sp-sumComb; multSolo=mp-mac;
    rec(c,:)=[id N mean(xp) max(xp) mean(mp) max(mp) mean(sp) max(sp) ...
        mean(op) max(op) 100*(1-mean(op)/Oref) 100*(1-max(op)/Oref) ...
        100*(1-mean(mp)/Mref) 100*(1-mean(sp)/Sref) ...
        mean(op+ep) max(op+ep) persistentOut];
    details(c).ID=id; details(c).Criterio=name; details(c).N=N;
    details(c).MultFase=mp; details(c).SumFase=sp; details(c).OpsFase=op;
    details(c).EstadosFase=xp; details(c).RestaErrorFase=ep;
    details(c).MACFase=mac; details(c).MultSinMACFase=multSolo;
    details(c).SumCombinacionFase=sumComb;
    firstSlow=repmat({'-'},N,1);
    if isNT, firstSlow{1}='Todos'; elseif ~isempty(slow)
        for j=1:N, firstSlow{j}=sprintf('S%d',slow(j)); end
    end
    tr=table(repmat(id,N,1),repmat({name},N,1),repmat(N,N,1),(0:N-1).', ...
        firstSlow,xp,mp,sp,op,ep,op+ep,hp,mac,multSolo,sumComb, ...
        'VariableNames',{'ID','Criterio','N','Fase','BloqueLento','EstadosActualizados', ...
        'Mult','Sum','Ops','RestaError','OpsConError','EscriturasSalidaRetenida', ...
        'MAC','MultSinMAC','SumCombinacion'});
    if isempty(TF), TF=tr; else, TF=[TF;tr]; end %#ok<AGROW>
end
names={details.Criterio}.';
TT=array2table(rec,'VariableNames',{'ID','N','nMedio','nMax','MultMedia','MultMax', ...
    'SumMedia','SumMax','OpsMedia','OpsMax','AhorroMedioPct','AhorroPicoPct', ...
    'AhorroMultPct','AhorroSumPct','OpsMediaConError','OpsMaxConError','MemSalida'});
TT.Criterio=names; TT=TT(:,[1 size(TT,2) 2:size(TT,2)-1]);
TT.MACMedia=arrayfun(@(v)mean(v.MACFase),details).';
TT.MACMax=arrayfun(@(v)max(v.MACFase),details).';
TT.MultSinMACMedia=arrayfun(@(v)mean(v.MultSinMACFase),details).';
TT.SumCombinacionMedia=arrayfun(@(v)mean(v.SumCombinacionFase),details).';
assert(max(abs(TT.OpsMedia-(2*TT.MACMedia+TT.MultSinMACMedia+TT.SumCombinacionMedia)))<tol);
TT.MemEstadoControl=n+TT.MemSalida;
TT.OpsPorSegundo=TT.OpsMedia/T;
TT.AhorroMedioConErrorPct=100*(1-TT.OpsMediaConError/(Oref+1));
TT.AhorroPicoConErrorPct=100*(1-TT.OpsMaxConError/(Oref+1));
TC=TT(1:nc,:); TNT=TT(nc+1:end,:);
assert(err<tol && errState<tol && errCount==0 && errOrder<tol,'Validacion fallida.');
assert(all(abs(TNT.OpsMedia-Oref./TNT.N)<tol) && all(TNT.OpsMax==Oref));
V=table(nc,numel(ns),numPhases,numSteps,err,errState,errCount,errOrder, ...
    'VariableNames',{'NumConfigIL_SR','NumRegNT','NumFases','NumPasosInstrumentados', ...
    'ErrorSalida','ErrorEstado','ErrorContadores','ErrorOrdenActualizado'});
end

function [v,m,s]=ca_dot(a,x)
% Producto escalar con primer termino asignado (no suma con cero).
assert(numel(a)==numel(x) && ~isempty(a));
v=a(1)*x(1); m=1; s=0;
for j=2:numel(a), v=v+a(j)*x(j); m=m+1; s=s+1; end
end

function [AN,BN]=ca_zoh(A,B,N)
AN=eye(size(A)); BN=zeros(size(B));
for j=1:N, AN=A*AN; BN=A*BN+B; end
end

function ca_figures(TC,TNT)
criteria={'Modal speed','Static gain','CB coupling','Hankel HSV'};
styles={'o-','s-','^-','d-'};
figure('Name','Arithmetic cost per base period','Color','w');
for p=1:2
    subplot(1,2,p); hold on; grid on;
    if p==1, field='OpsMedia'; ylabel('Mean arithmetic operations per T');
    else, field='OpsMax'; ylabel('Peak arithmetic operations per T'); end
    for j=1:4
        ix=strcmp(TC.Criterio,criteria{j}); [nn,ord]=sort(TC.N(ix)); v=TC.(field); v=v(ix);
        plot(nn,v(ord),styles{j},'LineWidth',1.3,'DisplayName',criteria{j});
    end
    plot(TNT.N,TNT.(field),'k--','LineWidth',1.3,'DisplayName','RegNT modal');
    plot([min(TNT.N) max(TNT.N)],[62 62],'k:','DisplayName','SR modal'); xlabel('Interlacing factor N');
    legend('Location','best');
end
end
