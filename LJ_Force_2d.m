function [forces,gamma3,pressure,coordination_number,mean_vel] = LJ_Force_2d(coords,rad,poisson,modulus,nPart,receptor,ligand,vels)


etab=0.0001;

% Initialize all forces to 0
forces = zeros(size(coords));
gamma3 = zeros(size(rad));
mean_vel=zeros(size(coords));
pressure = zeros(size(rad));
coordination_number=zeros(size(rad));

%new_linked_information=zeros(size(coords)); % since, the coordination number allowed is 2, its fine to use size of coords

% Get the number of particles
%nPart = size(coords,2);

f = 0.0001;

for part=1:nPart
%instead of looping over all pairs in the force calculation, find the distance between all
%pairs


dlist= sqrt(sum(bsxfun(@minus, coords(:,part), coords).^2, 1));

%checking if the cell is interacting with the wall 

%index each set of nearest distances
[d, ind] = sort(rad(part,1)+rad'-dlist);
                
                %begin_index=find(d==2*rad(part,1));
                begin_index=find(d>0);
                
             
                ind_closest=ind(begin_index); %previously ind(begin_index:end)
                
                coords_closest = coords(:,ind_closest);
                vels_closest=vels(:,ind_closest);
                coordination_number(part,1)=size(ind_closest,2)-1;
                %rad_closest=rad(ind_closest,1);
                %poission_closest=poisson(partA,1)
                for partA=1:(size(ind_closest,2))
                
                dr =  coords(:,part) - coords_closest(:,partA);
                
                
                if norm(dr) > 0.0
                    
                mean_vel(:,part)=mean_vel(:,part)+vels_closest(:,partA)/size(ind_closest,2);
                
                Rij = norm(dr);
                
                RijHat = dr/Rij;
                
                hij = (rad(ind_closest(partA),1) + rad(part,1) - Rij);
                
                Eij = ((1 - poisson(ind_closest(partA),1)^2)/(modulus(ind_closest(partA),1)) ...
                       + (1 - poisson(part,1)^2)/(modulus(part,1)));
                
                Rijf = (1/rad(part,1) + 1/rad(ind_closest(partA),1));
                
                %hij = max(0,h0);
                
                
                %areaint = pi*(1/Rijf)*hij;
                d_line=Rij;
                R_line=rad(part,1);
                r_line=rad(ind_closest(partA),1);
                
                areaint=sqrt(abs(4*d_line^2*R_line^2-(d_line^2-r_line^2+R_line^2)^2))/d_line;
                
                
                invDr2 = (hij)^(3/2); % 1/r^2
                
                forceFact = (invDr2/(0.75*(Eij)*sqrt(Rijf)))-areaint*f*0.5*(receptor(ind_closest(partA),1)*ligand(part,1)+receptor(part,1)*ligand(ind_closest(partA),1));
                
                 if (areaint > 0)
                   % pressure(part,1) = pressure(part,1)+ abs(forceFact/areaint);
			pressure(part,1) = pressure(part,1)+ dot(forceFact*RijHat,dr)/(2*pi*rad(part,1)^2);  %2 becasue 2D
                 end
                
                forces(:,part) = forces(:,part) + (forceFact*RijHat);
                
                
                end
                
                end

           
                
 
                
                
               
                
                
                
                
                
                
                
                
end




end
%for part=1:nPart
%instead of looping over all pairs in the force calculation, find the distance between all
%pairs



%dlist= sqrt(sum(bsxfun(@minus, coords(:,part), coords).^2, 1));

%index each set of nearest distances
%[d, ind] = sort(rad(part,1)+rad'-dlist);
                
                %begin_index=find(d==2*rad(part,1));
 %               begin_index=find(d>=-0.00001);
                
                %ind_closest = ind(2:(min(nPart,26))); %find the n nearest neighbors
  %              ind_closest=ind((begin_index):(end));
                
   %             coords_closest = coords(:,ind_closest);
    %            coordination_number(part,1)=size(ind_closest,2)-1;
                
     %            for partA=1:(size(ind_closest,2))
                    
                    
      %              dr1 =  coords_closest(:,partA)-coords(:,part);
                     
       %            if (norm(dr1) > 0.0)
                       
        %                Rij = norm(dr1);
         %               RijHat = dr1/Rij;
          %              cos_theta=RijHat(1,1);
           %             sin_theta=RijHat(2,1);
            %            if(sin_theta>=0)
             %               if(cos_theta>=0)
              %                  theta=asin(sin_theta);
               %             end
                %            if(cos_theta<=0)
                 %               theta=pi-asin(sin_theta);
                  %          end
                            
                            
                   %     end
                    %     if(sin_theta<=0)
                     %       if(cos_theta>=0)
                      %          theta=2*pi-abs(asin(sin_theta));
                       %     end
                        %    if(cos_theta<=0)
                         %       theta=pi+abs(asin(sin_theta));
                          %  end
                            
                            
                      %  end
                        
                    
                   % bond_orientation(part,1)=bond_orientation(part,1)+exp(6*1i*theta)/coordination_number(part,1);
                    
                    
                  % end
                   
                 
                    
                    
                    
                    
               % end
 %                 bond_orientation_mag(part,1)=(abs(bond_orientation(part,1)))^2;
                
                
%end
                
                

