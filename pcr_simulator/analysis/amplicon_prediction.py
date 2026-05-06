import numpy as np
from ..models.dna import DNASequence

class AmpliconPredictor:
    """PCR ürünlerinin tahmin edilmesi için sınıf"""
    
    def __init__(self, template, primers):
        """
        template: Kalıp DNA dizisi
        primers: Primer listesi veya çifti
        """
        self.template = template if isinstance(template, DNASequence) else DNASequence(template)
        self.primers = primers if isinstance(primers, list) else [primers]
        
    def predict_all_amplicons(self, min_length=50, max_length=3000):
        """Tüm olası amplikonları tahmin et"""
        binding_sites = self._find_all_binding_sites()
        amplicons = []
        
        # Her primer çifti için olası amplikonları bul
        for i, p1 in enumerate(self.primers):
            for j, p2 in enumerate(self.primers):
                if i == j:
                    continue  # Aynı primer
                    
                # p1 ve p2 arasındaki amplikonları bul
                amplicons.extend(self._predict_amplicons_for_pair(p1, p2, binding_sites, min_length, max_length))
                
        return sorted(amplicons, key=lambda x: x['score'], reverse=True)
        
    def _find_all_binding_sites(self):
        """Tüm primerlerin bağlanma bölgelerini bul"""
        binding_sites = {}
        
        for primer in self.primers:
            binding_sites[primer.name] = primer.find_binding_sites(self.template)
            
        return binding_sites
        
    def _predict_amplicons_for_pair(self, forward, reverse, binding_sites, min_length, max_length):
        """Belirli bir primer çifti için amplikonları tahmin et"""
        amplicons = []
        
        # İleri primerin bağlanma bölgeleri
        for f_site in binding_sites[forward.name]:
            f_pos = f_site['position']
            
            # Geri primerin bağlanma bölgeleri
            for r_site in binding_sites[reverse.name]:
                r_pos = r_site['position'] + len(reverse.sequence)  # Geri primerin 3' ucu
                
                # Amplikon üretecek doğru yönelimde mi?
                if f_pos < r_pos:
                    length = r_pos - f_pos
                    if min_length <= length <= max_length:
                        # Amplikon kalitesi
                        quality_score = f_site['match_ratio'] * r_site['match_ratio']
                        
                        amplicons.append({
                            'start': f_pos,
                            'end': r_pos,
                            'length': length,
                            'forward_primer': forward.name,
                            'reverse_primer': reverse.name,
                            'sequence': self.template.sequence[f_pos:r_pos],
                            'score': quality_score
                        })
                        
        return amplicons
        
    def get_best_amplicon(self):
        """En olası amplikonu döndür"""
        all_amplicons = self.predict_all_amplicons()
        return all_amplicons[0] if all_amplicons else None
        
    def predict_pcr_efficiency(self):
        """Amplikonların genel PCR verimliliğini tahmin et"""
        amplicons = self.predict_all_amplicons()
        
        if not amplicons:
            return 0.0
            
        # Toplam skoru hesapla
        total_score = sum(amp['score'] for amp in amplicons)
        
        # Normalize edilmiş verimlilik
        # İdeal: Tek bir yüksek kaliteli amplikon (1'e yakın)
        # Kötü: Çok sayıda düşük kaliteli amplikon
        if len(amplicons) == 1:
            return amplicons[0]['score']
        else:
            # Birden fazla amplikonun varlığı spesifikliği düşürür
            specificity_penalty = 1 / (1 + 0.5 * (len(amplicons) - 1))
            return total_score * specificity_penalty / len(amplicons)