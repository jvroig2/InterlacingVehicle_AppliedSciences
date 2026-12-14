%% SEGUIMIENTO VARIABLE Y RECHAZO DE PERTURBACIONES (I2O2)
% Complemento de prestaciones_incertidumbre.m. No limpia ni sobrescribe
% variables de los estudios anteriores. MATLAB R2016b+, Control Toolbox.
% Planta NOMINAL (vx=10 m/s), N=7,8, cuatro criterios, SR y RegNT.
% Todas las fases de inicio del reloj; no se reinicia al perturbar.
%% 1. Opciones
N_RP = [7 8];
Tend_RP = 20;                  % s
Aref_RP = 0.1;                % rad/s, amplitud seno y referencia constante
freq_RP = 0.2;                % Hz (4 periodos en 20 s)
tdist_RP = 10;                % s, instante del escalon de perturbacion
Adist_RP = 0.01;              % rad, perturbacion aditiva a entrada planta
figuras_RP = true;
exportar_RP = false;
tol_RP = 1e-8;

req_RP={'Pd_IL','Kd_IL','Am_IL','Bm_IL','Cm_IL','Dm_IL','Ts_IL', ...
    'resultados_IL','tablaCriterios_IL'};
for k_RP=1:numel(req_RP)
    assert(exist(req_RP{k_RP},'var')==1,'Falta %s. Ejecutar scripts previos.',req_RP{k_RP});
end
ref_RP=[];
if exist('tablaFases_PI','var') && exist('t_PI','var') && ...
        abs(t_PI(end)-10)<tol_RP && Tend_RP>=10
    ref_RP=tablaFases_PI;
end
[tablaSeno_RP,tablaPert_RP,tablaResumenSeno_RP,tablaResumenPert_RP, ...
    senales_RP,validacion_RP,referenciasSR_RP]=rp_run(Pd_IL,Kd_IL, ...
    Am_IL,Bm_IL,Cm_IL,Dm_IL,Ts_IL,resultados_IL,tablaCriterios_IL, ...
    N_RP,Tend_RP,Aref_RP,freq_RP,tdist_RP,Adist_RP,tol_RP,ref_RP);

%% 2. Presentacion
fprintf('\n--- NORMALIZADORES SR ---\n');disp(referenciasSR_RP);
fprintf('\n--- SEGUIMIENTO SINUSOIDAL: TODAS LAS FASES ---\n');
disp(tablaResumenSeno_RP);
fprintf('\n--- RECHAZO DE PERTURBACION: TODAS LAS FASES ---\n');
disp(tablaResumenPert_RP);
fprintf('\n--- VALIDACIONES ---\n');disp(validacion_RP);
if figuras_RP
    rp_plot(tablaSeno_RP,tablaPert_RP,senales_RP,N_RP);
end
if exportar_RP
    writetable(tablaSeno_RP,'referencia_variable_fases.csv');
    writetable(tablaPert_RP,'perturbacion_fases.csv');
    writetable(tablaResumenSeno_RP,'referencia_variable_resumen.csv');
    writetable(tablaResumenPert_RP,'perturbacion_resumen.csv');
    save('prestaciones_referencia_perturbacion.mat','tablaSeno_RP','tablaPert_RP', ...
        'tablaResumenSeno_RP','tablaResumenPert_RP','senales_RP','validacion_RP', ...
        'referenciasSR_RP','N_RP','Tend_RP','Aref_RP','freq_RP','tdist_RP','Adist_RP','Ts_IL');
end

%% FUNCIONES LOCALES
function [TS,TD,RS,RD,S,V,R]=rp_run(Pd,Kd,A,B,C,D,T,rrs,tc,Ns,Tend,Ar,fr,td,Ad,tol,ref)
assert(issiso(Pd)&&issiso(Kd)&&abs(Pd.Ts-T)<1e-12&&abs(Kd.Ts-T)<1e-12);
assert(isscalar(Ar)&&Ar>0&&isscalar(Ad)&&Ad~=0&&isscalar(fr)&&fr>0);
assert(Tend>td&&td>=0&&Tend>=2/fr&&fr<1/(2*T));
assert(abs(Tend/T-round(Tend/T))<1e-9&&abs(td/T-round(td/T))<1e-9);
assert(numel(rrs)==height(tc)&&numel(unique(tc.ID))==height(tc));
assert(all(ismember(Ns,tc.N))&&all(Ns>1)&&numel(unique(Ns))==numel(Ns));
Ns=Ns(:); [Ap,Bp,Cp,Dp]=ssdata(Pd); [Ak,Bk,Ck,Dk]=ssdata(Kd);
assert(norm(Dp,inf)<1e-12,'Se requiere planta estrictamente propia.');
assert(norm(D,inf)<1e-12&&norm(Dk,inf)<1e-12,'Se esperaba D=0 en el regulador validado.');
ixSR=find(strcmp(tc.Criterio,'SR')); assert(isscalar(ixSR));
ixIL=find(ismember(tc.N,Ns)&~strcmp(tc.Criterio,'SR'));
ix=[ixSR;ixIL]; assert(all(tc.EstableNominal(ix)));
for n=Ns.'
    assert(sum(tc.N(ixIL)==n)==4,'Se requieren cuatro criterios por N.');
end
ids=[tc.ID(ix);-Ns]; nn=[tc.N(ix);Ns];
crit=[tc.Criterio(ix);repmat({'RegNT'},numel(Ns),1)];
nmed=[tc.nMedio(ix);size(Ak,1)./Ns];
t=(0:round(Tend/T)).'*T; kd=round(td/T); post=(kd+1):numel(t);
r=Ar*sin(2*pi*fr*t); rc=Ar*ones(size(t)); d=zeros(size(t));d(post)=Ad;
% Ultimos dos periodos completos; extremo derecho excluido para RMS.
steady=t>=Tend-2/fr-T*1e-7 & t<Tend-T*1e-7;
last=t>=Tend-1-T*1e-7;
z=zeros(size(t));
[ys,us,es]=rp_uniform(Ap,Bp,Cp,Ak,Bk,Ck,Dk,1,r,z,0);
[yb,ub,eb]=rp_uniform(Ap,Bp,Cp,Ak,Bk,Ck,Dk,1,rc,z,0);
[yd,ud,ed]=rp_uniform(Ap,Bp,Cp,Ak,Bk,Ck,Dk,1,rc,d,0);
JE0=sum(es.^2); JU0=sum(us.^2);
JDE0=sum((yd(post)-yb(post)).^2); JDU0=sum((ud(post)-ub(post)).^2);
assert(all(isfinite([JE0 JU0 JDE0 JDU0]))&&all([JE0 JU0 JDE0 JDU0]>0));
% Verificacion independiente del SR, sistema cerrado con dos entradas [r,d].
Acl=[Ap-Bp*Dk*Cp,Bp*Ck;-Bk*Cp,Ak];
Bcl=[Bp*Dk,Bp;Bk,zeros(size(Bk))];
Ccl=[Cp,zeros(1,size(Ak,1));-Dk*Cp,Ck]; Dcl=[0,0;Dk,0];
CL=ss(Acl,Bcl,Ccl,Dcl,T); assert(max(abs(eig(Acl)))<1);
a=lsim(CL,[r,z],t); b=lsim(CL,[rc,z],t); c=lsim(CL,[rc,d],t);
errSR=max([pt_err(a(:,1),ys),pt_err(a(:,2),us),pt_err(b(:,1),yb), ...
    pt_err(b(:,2),ub),pt_err(c(:,1),yd),pt_err(c(:,2),ud)]);
rows=sum(nn); nr=numel(t); Y=zeros(nr,rows); U=Y; E=Y; Yb=Y; Ub=Y; Yd=Y; Ud=Y;
DY=Y; DU=Y; ds=nan(rows,13); dd=nan(rows,16); labels=cell(rows,1); first=labels; firstD=labels;
errLift=0;errModal=0;errSuper=0;errPre=0;errRegression=NaN;nreg=0;errDC=0; row=0;
% Equilibrio incremental ante perturbacion constante a la entrada.
xeq=(eye(size(Acl))-Acl)\(Bcl(:,2)*Ad);
dyss=Ccl(1,:)*xeq; duss=Ccl(2,:)*xeq;
for ic=1:numel(ids)
    n=nn(ic); isNT=ic>numel(ix);
    if isNT
        [An,Bn]=pt_zoh(Ak,Bk,n);
        [Apn,Bpn]=pt_zoh(Ap,Bp,n);
        rho=max(abs(eig([Apn-Bpn*Dk*Cp,Bpn*Ck;-Bn*Cp,An])));
        sim=@(rr,dist,f)rp_uniform4(Ap,Bp,Cp,An,Bn,Ck,Dk,n,rr,dist,f);
    else
        rr=rrs(ix(ic));assert(rr.N==n&&strcmp(rr.criterio,crit{ic}));
        assert(numel(rr.F)==n);
        rho=max(abs(eig(rr.Phi)));
        sim=@(refsig,dist,f)rp_i2o2(Ap,Bp,Cp,A,B,C,D,rr,refsig,dist,f);
    end
    assert(rho<1,'Configuracion nominal inestable: ID=%d.',ids(ic));
    for f=0:n-1
        row=row+1; fd=mod(kd+f,n);
        [y,u,e,er1]=sim(r,z,f);
        [y0,u0,e0,er2]=sim(rc,z,f);
        [yp,up,ep,er3]=sim(rc,d,f);
        [dy,du,~,er4]=sim(z,d,f); % prueba independiente de superposicion
        yy=yp-y0; uu=up-u0;
        assert(all(isfinite([y;u;e;y0;u0;e0;yp;up;ep;dy;du])));
        errLift=max([errLift,er1,er2,er3,er4]);
        errSuper=max([errSuper,pt_err(yy,dy),pt_err(uu,du),pt_err(ep-e0,-dy)]);
        errPre=max([errPre,norm(yy(1:kd),inf),norm(uu(1:kd),inf)]);
        if ids(ic)==tc.ID(ixSR)
            errModal=max([errModal,pt_err(y,ys),pt_err(u,us),pt_err(y0,yb), ...
                pt_err(u0,ub),pt_err(yp,yd),pt_err(up,ud)]);
        end
        % Comprobar la regresion con el ensayo de escalon de 10 s: escalado lineal.
        if ~isempty(ref)
            ir=find(abs(ref.Vx-10)<tol & ref.ID==ids(ic) & ref.N==n & ref.Fase==f & strcmp(ref.Criterio,crit{ic}));
            assert(isscalar(ir),'No se encuentra caso nominal previo en tablaFases_PI.');
            m=t<=10+T*1e-7;
            er=max(pt_err(sum(e0(m).^2)/Ar^2,ref.JE(ir)),pt_err(sum(u0(m).^2)/Ar^2,ref.JU(ir)));
            if isnan(errRegression),errRegression=er;else,errRegression=max(errRegression,er);end
            nreg=nreg+1;
        end
        labels{row}=crit{ic};
        if isNT
            first{row}=sprintf('Todos en k=%d',mod(-f,n));
            firstD{row}=sprintf('Todos en k_d+%d',mod(-fd,n));
        elseif n==1
            first{row}='SR';firstD{row}='SR';
        else
            first{row}=sprintf('S%d',rr.bloquesLentos(f+1));
            firstD{row}=sprintf('S%d',rr.bloquesLentos(fd+1));
        end
        je=sum(e.^2);ju=sum(u.^2);jer=je/JE0;jur=ju/JU0;
        ds(row,:)=[ids(ic),n,f,nmed(ic),je,ju,jer,jur,(jer+jur)/2, ...
            sqrt(mean(e(steady).^2)),max(abs(e)),max(abs(u)),rho];
        jde=sum(yy(post).^2);jdu=sum(uu(post).^2);jder=jde/JDE0;jdur=jdu/JDU0;
        dd(row,:)=[ids(ic),n,f,fd,nmed(ic),jde,jdu,jder,jdur,(jder+jdur)/2, ...
            max(abs(yy(post))),max(abs(uu(post))),yy(end),uu(end), ...
            max(abs(yy(last)-dyss)),max(abs(uu(last)-duss))];
        Y(:,row)=y;U(:,row)=u;E(:,row)=e;Yb(:,row)=y0;Ub(:,row)=u0;
        Yd(:,row)=yp;Ud(:,row)=up;DY(:,row)=yy;DU(:,row)=uu;
        % DC gain preservation: finite-time residual is reported, not asserted.
        errDC=max(errDC,abs(yy(end)-dyss));
    end
end
assert(row==rows);
TS=array2table(ds,'VariableNames',{'ID','N','Fase','nMedio','JE','JU','JErel','JUrel','J', ...
    'RMSErrorUltimos2Periodos','eAbsMax','uAbsMax','rhoPhi'});
TS.Criterio=labels;TS.PrimeraEtapa=first;
TD=array2table(dd,'VariableNames',{'ID','N','Fase','FasePert','nMedio','JDE','JDU','JDErel','JDUrel','JD', ...
    'PicoDeltaY','PicoDeltaU','DeltaYFinal','DeltaUFinal','DesvEquilibrioYUltimoSeg','DesvEquilibrioUUltimoSeg'});
TD.Criterio=labels;TD.PrimeraEtapaPert=firstD;
RS=rp_summary(TS,false); RD=rp_summary(TD,true);
S=struct('t',t,'rSeno',r,'rConst',rc,'d',d,'ySeno',Y,'uSeno',U,'eSeno',E, ...
    'ySinPert',Yb,'uSinPert',Ub,'yConPert',Yd,'uConPert',Ud,'deltaY',DY,'deltaU',DU, ...
    'tdist',td,'dyss',dyss,'duss',duss);
R=table(JE0,JU0,JDE0,JDU0,dyss,duss,'VariableNames', ...
    {'JE_T','JU_T','JDE_T','JDU_T','DeltaYss','DeltaUss'});
V=table(rows,errSR,errModal,errLift,errSuper,errPre,errRegression,nreg,errDC, ...
    'VariableNames',{'CasosPorEnsayo','SRvsLsim','SRmodal','LiftingForzado', ...
    'Superposicion','AntesPerturbacion','RegresionEscalon10s','NumRegresion','MaxDesvFinalEquilibrioY'});
assert(all([errSR,errModal,errLift,errSuper,errPre]<tol),'Falla validacion numerica.');
if ~isnan(errRegression),assert(errRegression<tol,'Falla regresion con escalon nominal anterior.');end
fprintf('%d casos por ensayo (SR + IL + RegNT); %d ensayos principales.\n',rows,2*rows);
end

function R=rp_summary(TF,isDist)
ids=unique(TF.ID,'stable');R=TF([],{'ID','Criterio','N','nMedio'});
a=nan(numel(ids),9); phase=nan(numel(ids),1); phaseD=phase; label=cell(numel(ids),1);
for k=1:numel(ids)
    ii=find(TF.ID==ids(k));R=[R;TF(ii(1),R.Properties.VariableNames)]; %#ok<AGROW>
    if isDist
        v=TF.JD(ii); er=TF.JDErel(ii);ur=TF.JDUrel(ii);
        p1=TF.PicoDeltaY(ii);p2=TF.PicoDeltaU(ii);
    else
        v=TF.J(ii);er=TF.JErel(ii);ur=TF.JUrel(ii);
        p1=TF.RMSErrorUltimos2Periodos(ii);p2=TF.uAbsMax(ii);
    end
    [mx,iw]=max(v); q=ii(iw); f0=ii(TF.Fase(ii)==0);assert(isscalar(f0));
    a(k,:)=[v(TF.Fase(ii)==0),min(v),mean(v),mx,100*(mx-min(v)),max(er),max(ur),max(p1),max(p2)];
    phase(k)=TF.Fase(q);
    if isDist,phaseD(k)=TF.FasePert(q);label{k}=TF.PrimeraEtapaPert{q};else,label{k}=TF.PrimeraEtapa{q};end
end
if isDist
    names={'JDfase0','JDmin','JDmedio','JDmax','RangoJD_pp','JDErelMax','JDUrelMax','PicoDeltaYMax','PicoDeltaUMax'};
else
    names={'Jfase0','Jmin','Jmedio','Jmax','RangoJ_pp','JErelMax','JUrelMax','RMSErrorMax','uAbsMax'};
end
R=[R,array2table(a,'VariableNames',names)]; R.FasePeor=phase;
if isDist,R.FasePertPeor=phaseD;end
R.EtapaPeor=label;
end

function rp_plot(TS,TD,S,Ns)
% Una figura por ensayo: columnas N=7,8; fase de peor indice de cada caso.
% Los paneles comparan fases potencialmente distintas: envolvente de casos,
% NO una trayectoria simultanea con el mismo reloj de todas las particiones.
names={'SR','Modal speed','Static gain','CB coupling','Hankel HSV','RegNT'};
colors=lines(numel(names));colors(1,:)=[0 0 0];
for experiment=1:2
    if experiment==1,TF=TS;v=TF.J;nm='Sinusoidal tracking - worst phase';
    else,TF=TD;v=TF.JD;nm='Input disturbance rejection - worst phase';end
    figure('Name',nm,'Color','w');
    for j=1:numel(Ns)
        n=Ns(j);
        for p=1:2
            subplot(2,numel(Ns),(p-1)*numel(Ns)+j);hold on;grid on;
            if experiment==1&&p==1
                plot(S.t,S.rSeno,'k:','DisplayName','Reference');
            end
            for c=1:numel(names)
                q=find(strcmp(TF.Criterio,names{c}) & (TF.N==n | strcmp(TF.Criterio,'SR')));
                [~,iw]=max(v(q)); k=q(iw);
                lab=sprintf('%s (f=%d)',names{c},TF.Fase(k));
                if experiment==1
                    if p==1,plot(S.t,S.ySeno(:,k),'Color',colors(c,:),'DisplayName',lab);
                    else,stairs(S.t,S.uSeno(:,k),'Color',colors(c,:),'DisplayName',lab);end
                else
                    ix=S.t>=S.tdist;
                    if p==1,plot(S.t(ix)-S.tdist,S.deltaY(ix,k),'Color',colors(c,:),'DisplayName',lab);
                    else,stairs(S.t(ix)-S.tdist,S.deltaU(ix,k),'Color',colors(c,:),'DisplayName',lab);end
                end
            end
            if experiment==1
                xlabel('Time (s)');if p==1,ylabel('Yaw rate (rad/s)');else,ylabel('Steering angle (rad)');end
            else
                xlabel('Time since disturbance (s)');if p==1,ylabel('Delta yaw rate (rad/s)');else,ylabel('Delta steering (rad)');end
            end
            if p==1,title(sprintf('N=%d, worst phase',n));legend('Location','best');end
        end
    end
end
end

function [y,u,e,err]=rp_uniform4(Ap,Bp,Cp,A,B,C,D,N,r,d,f)
[y,u,e]=rp_uniform(Ap,Bp,Cp,A,B,C,D,N,r,d,f);err=0;
end

function [y,u,e]=rp_uniform(Ap,Bp,Cp,A,B,C,D,N,r,d,f)
% A,B ya rediscretizados a NT. Salida de control retenida; d a T.
xp=zeros(size(Ap,1),1);xc=zeros(size(A,1),1);uh=0;
y=zeros(size(r));u=y;e=y;
for k=1:numel(r)
    y(k)=Cp*xp;e(k)=r(k)-y(k);
    if mod(k-1+f,N)==0,uh=C*xc+D*e(k);xc=A*xc+B*e(k);end
    u(k)=uh;xp=Ap*xp+Bp*(uh+d(k));
end
end

function [y,u,e,err]=rp_i2o2(Ap,Bp,Cp,A,B,C,D,rr,r,d,phase0)
% Adaptacion de pt_i2o2 validado: unica nueva entrada Bp*d(k) a la planta.
% u es la orden del controlador, NO u+d. F autonomo sin modificaciones.
N=rr.N;groups=rr.slowGroups;ng=numel(groups);
assert((ng==0&&N==1)||ng==N);
np=size(Ap,1);nc=size(A,1);nx=np+nc+ng;
fast=setdiff(1:nc,[groups{:}],'stable');
AN=cell(1,ng);BN=AN;
for q=1:ng,ii=groups{q};[AN{q},BN{q}]=pt_zoh(A(ii,ii),B(ii),N);end
xp=zeros(np,1);xc=zeros(nc,1);h=zeros(ng,1);XL=zeros(nx,1);
G=cell(1,N);U=G;H=[Bp;zeros(nc+ng,1)];
for j=1:N
    gj=zeros(nx,1);gj(1:np)=Bp*D;gj(np+fast)=B(fast);
    uj=zeros(1,nx);uj(1:np)=-D*Cp;uj(np+fast)=C(fast);uj(np+nc+1:end)=1;
    if ng>0
        ii=groups{j};gj(np+ii)=BN{j};uj(np+ii)=C(ii);uj(np+nc+j)=0;
    end
    G{j}=gj;U{j}=uj;assert(isequal(size(rr.F{j}),[nx nx]));
end
y=zeros(size(r));u=y;e=y;err=0;
for k=1:numel(r)
    j=mod(k-1+phase0,N)+1;
    y(k)=Cp*xp;e(k)=r(k)-y(k);
    if ng>0
        ii=groups{j};h(j)=C(ii)*xc(ii);
        xc(ii)=AN{j}*xc(ii)+BN{j}*e(k);
    end
    u(k)=C(fast)*xc(fast)+D*e(k)+sum(h);
    xc(fast)=A(fast,fast)*xc(fast)+B(fast)*e(k);
    xp=Ap*xp+Bp*(u(k)+d(k));
    err=max([err,pt_err(y(k),Cp*XL(1:np)),pt_err(u(k),U{j}*XL+D*r(k))]);
    XL=rr.F{j}*XL+G{j}*r(k)+H*d(k);
    err=max(err,pt_err([xp;xc;h],XL));
end
end

function [AN,BN]=pt_zoh(A,B,N)
AN=eye(size(A));BN=zeros(size(B));
for j=1:N,AN=A*AN;BN=A*BN+B;end
end

function v=pt_err(a,b)
v=norm(a-b,inf)/max([1,norm(a,inf),norm(b,inf)]);
end
