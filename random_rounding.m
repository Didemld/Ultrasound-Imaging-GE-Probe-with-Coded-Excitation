function [W_cvxrand, w_cvxrand, mses, bestmse, ws] = random_rounding( W_cvx, A, Cx, Cn, ...
    nof_subchannels, nof_channels, nof_it, savew )


nof_pixels = size(A,2);
nof_masks = size(W_cvx,3);

ww_cvx = reshape(diag(W_cvx(:,:,1)), [nof_subchannels nof_channels]);
Cxi = inv(Cx);
Cni = inv(Cn);

[U,S,V] = svd(W_cvx(:,:,1));
Wch = U*sqrt(S)*V';

bestmse = inf;
mses = zeros(nof_it,1);

for it = 1:nof_it
    
    b = Wch*randn(nof_channels*nof_subchannels,nof_masks); 
           
    ww_temp = zeros(nof_subchannels, nof_channels, nof_masks);
    for j = 1:nof_masks
        for i = 1:nof_channels

            nstart = (i-1)*nof_subchannels + 1;
            nend = i*nof_subchannels;
            [~,idxrand] = max(abs( b(nstart:nend,j) ));

            ww_temp( idxrand, i, j ) = 1;
        end
    end
    
    Atotal = [];
    for j = 1:nof_masks
        idx = find(vec( ww_temp(:,:,j) ));
        Atemp = sum( A(:,:,idx), 3 );
        Atotal = [ Atotal ; Atemp ];
    end
    mses(it) = 1/nof_pixels * trace(inv( Cxi + Atotal'*Cni*Atotal ));
    
    if mses(it) < bestmse
        bestmse = mses(it);
        w_best = ww_temp;
    end
    
    if exist('savew','var')
        if savew
            ws(:,it) = vec(ww_temp);
        end
    end
        
    
end

for j = 1:nof_masks
    w_cvxrand(:,j) = vec(w_best(:,:,j));
    W_cvxrand(:,:,j) = w_cvxrand(:,j) * w_cvxrand(:,j)';
end