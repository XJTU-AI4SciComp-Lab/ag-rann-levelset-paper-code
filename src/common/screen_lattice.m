function [signs,stats] = screen_lattice(predictor,axes4,model)
%SCREEN_LATTICE Check both signs on the full lattice in double precision.
% Use Chebyshev interpolation of the fitted Gaussian sums solely to certify
% signs safely separated from zero. Close, nonfinite and regularly probed
% vertex values are evaluated with the original unfactored double-precision model.
% After screening, every retained parent rectangle is rechecked directly.
%
% For h(z)=exp(-z^2/2), the Gaussian characteristic function gives
% sup|h^(m)| <= E|Z|^m = m!/(2^(m/2)*(m/2)!) for m even, Z~N(0,1).
% On an interval of length L the monic nodal polynomial on m Chebyshev
% roots is bounded by 2*(L/4)^m. Thus the interpolation remainder for
% one coordinate has the bound below, including the absolute sum of
% output weights. Telescoping the four interpolation operators multiplies
% each coordinate error by at most the preceding Lebesgue factors.
sizes=cellfun(@numel,axes4);
width=cellfun(@(x)x(end)-x(1),axes4);
a=width(:).*max(abs(model.W),[],2);
cn=max(sum(abs(model.C),1));assert(cn>0);
nv=zeros(1,4);nodes=cell(1,4);A=cell(1,4);
leb=ones(1,4);err=zeros(1,4);
for i=1:4
    for m=14:2:160
        err(i)=2*cn*(a(i)/4)^m/(2^(m/2)*factorial(m/2));
        if err(i)<1e-13,break;end
    end
    assert(err(i)<1e-13)
    nv(i)=m;theta=((1:m)-.5)*pi/m;
    c=cos(theta);x=axes4{i}(:);
    nodes{i}=(x(1)+x(end))/2+(x(end)-x(1))*c/2;
    % DCT interpolation matrix, no divisions by distances to nodes.
    t=acos(max(-1,min(1,2*(x-x(1))/(x(end)-x(1))-1)));
    A{i}=(1+2*cos(t*(1:m-1))*cos((1:m-1)'*theta))/m;
    leb(i)=max(sum(abs(A{i}),2));
end
interp=sum(err.*[1 cumprod(leb(1:3))]);
% A conservative extra guard for evaluation, summation, coordinate
% scaling and transform roundoff, checked in a separate direct probe.
guard=max(1e-6,16*eps*prod(leb)*cn*(size(model.C,1)+100*max(nv)));
tol=guard+interp;
fprintf('GRID %s Chebyshev %s bound %.3g guard %.3g\n',mat2str(sizes),mat2str(nv),interp,guard)
% Evaluate both components on the common Chebyshev tensor in blocks.
V=zeros(prod(nv),2);bs=65536;
for q=1:bs:size(V,1)
    ids=(q:min(q+bs-1,size(V,1)))';
    V(ids,:)=predictor(gather_points(ids,nodes,nv));
end
% After each product, the axis just interpolated is the last tensor
% index. The last axis is interpolated in slabs to limit GPU memory.
P=cell(1,2);
for j=1:2
    v=transfer(V(:,j),model.on_gpu);
    for i=1:3
        v=reshape(v,nv(i),[])'*transfer(A{i}',model.on_gpu);
    end
    P{j}=reshape(v,nv(4),[])';
end
clear v V
signs=zeros(prod(sizes),2,'int8'); ncheck=0;nuncertain=0;probeErr=0;offset=0;
slab=12;
for q=1:slab:sizes(4)
    jj=q:min(q+slab-1,sizes(4));
    M=transfer(A{4}(jj,:)',model.on_gpu);
    v1=reshape(P{1}*M,[],1);v2=reshape(P{2}*M,[],1);
    n=numel(v1);ids=offset+(1:n);
    signs(ids,1)=to_host(int8(sign(v1)));signs(ids,2)=to_host(int8(sign(v2)));
    uncertain=to_host(find(~(abs(v1)>tol & abs(v2)>tol)));
    nuncertain=nuncertain+numel(uncertain);
    test=unique([uncertain;round(linspace(1,n,2048))']);
    value=predictor(gather_points(offset+test,axes4,sizes));
    diff=max(abs(value-to_host([v1(test),v2(test)])),[],'all');
    assert(isfinite(diff) && diff<tol && all(isfinite(value(:))));
    signs(offset+test,:)=int8(sign(value));
    ncheck=ncheck+numel(test);probeErr=max(probeErr,diff);
    offset=offset+n;
    clear v1 v2 ids
end
assert(offset==prod(sizes))
stats=struct('grid',sizes,'order',nv,'interpolation_bound',interp,'guard',guard, ...
    'uncertain',nuncertain,'direct_nodes',ncheck,'probe_error',probeErr);
fprintf('GRID screened %d vertices, directly checked %d including %d uncertain, max difference %.3g\n',offset,ncheck,nuncertain,probeErr)
end
function x=gather_points(ids,axes4,nv)
s=cell(1,4);[s{:}]=ind2sub(nv,ids);
x=zeros(numel(ids),4);
for j=1:4,x(:,j)=reshape(axes4{j}(s{j}),[],1);end
end

function v = transfer(v, on_gpu)
if on_gpu
    v = gpuArray(v);
end
end

function v = to_host(v)
if isa(v, 'gpuArray')
    v = gather(v);
end
end
