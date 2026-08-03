function plot_level_set(T, Pr)

% figure
% hold on
% P = Pr.real_x(T, [Pr.xx(:), Pr.zz(:)]);
% surf(reshape(P(:, 1), Pr.nlf, Pr.nlf), reshape(P(:, 2), Pr.nlf, Pr.nlf), reshape(Pr.real_u(T, [Pr.xx(:), Pr.zz(:)]), Pr.nlf, Pr.nlf), EdgeColor="none")
% axis([Pr.r_x1, Pr.r_x2, Pr.r_x1, Pr.r_x2, Pr.r_p1, Pr.r_p2])
% % if isfield(Pr, 'ind')
% %     D = min(dist([T * ones(size(Pr.xxx(:))) Pr.xxx(:) Pr.zzz(:) Pr.ppp(:)], [Pr.tttt(Pr.ind) Pr.xxxx1(Pr.ind) Pr.xxxx2(Pr.ind) Pr.pppp(Pr.ind)]'), [], 2);
% %     I = D < sqrt(2 * ((Pr.r_x2 - Pr.r_x1) / Pr.nlf) ^ 2 + ((Pr.r_p2 - Pr.r_p1) / Pr.nlf) ^ 2) / 2;
% %     V = nan * 0 * Pr.V;
% %     V(I) = Pr.V(I);
% % else
%     V = Pr.V;
% % end
% % view(3);
% % figure
% isosurface(Pr.xxx, Pr.zzz, Pr.ppp, V, 0);
% view(3);
% 
% % figure
% % if T == 0
% %     hold on
% %     colorbar;
% % end 
% % if T == -1
% %     V = zeros(size(Pr.V)) * nan;
% %     V(Pr.ind) = Pr.V(Pr.ind);
% % else
% %     V = Pr.V;
% % end
% % s = isosurface(Pr.xxx, Pr.ppp, Pr.ttt, reshape(V, Pr.nlf, Pr.nlf, Pr.nlf), 0);
% % isosurface(Pr.xxx, Pr.ppp, Pr.ttt, reshape(V, Pr.nlf, Pr.nlf, Pr.nlf), 0);
% % view(-38, 30);
% end
