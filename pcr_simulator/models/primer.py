import numpy as np
from .dna import DNASequence

class Primer(DNASequence):
    """Primer dizisi modeli ve özellikleri"""
    
    def __init__(self, sequence, name=None):
        super().__init__(sequence)
        self.name = name if name else f"Primer-{id(self)}"
        self._check_primer_quality()
        
    def _check_primer_quality(self):
        """Primer kalitesini kontrol et"""
        self.hairpin_score = self.calculate_hairpin_potential()
        self.self_dimer_score = self._calculate_self_dimer_potential()
        
    def _calculate_self_dimer_potential(self):
        """Self-dimer oluşturma potansiyelini hesapla"""
        # Bu basit bir yaklaşımdır, gerçek implementasyon daha karmaşık olmalıdır
        dimer_score = 0
        rev_comp = self.get_reverse_complement()
        
        for i in range(len(self.sequence) - 3):
            for j in range(len(rev_comp) - 3):
                matches = sum(self.sequence[i+k] == rev_comp[j+k] for k in range(3))
                if matches >= 2:
                    dimer_score += matches
                    
        return dimer_score / len(self.sequence)  # Normalize edilmiş puan
        
    def calculate_specificity(self, template):
        """Primer'in template'e özgüllüğünü hesapla"""
        # Basitleştirilmiş özgüllük modeli
        # Gerçek implementasyonda Smith-Waterman gibi algoritma kullanılabilir
        
        # Varsayılan değer
        return 0.95  # Genellikle yüksek özgüllük
        
    def find_binding_sites(self, template):
        """Template üzerindeki potansiyel bağlanma bölgelerini bul"""
        # Basitleştirilmiş yaklaşım (tam eşleşme arama)
        # Gerçek implementasyonda kısmi eşleşmeler ve mismatch'ler de hesaba katılmalıdır
        binding_sites = []
        
        # Template üzerinde primer dizisini ara
        for i in range(len(template.sequence) - len(self.sequence) + 1):
            matches = sum(self.sequence[j] == template.sequence[i+j] for j in range(len(self.sequence)))
            match_ratio = matches / len(self.sequence)
            
            if match_ratio > 0.8:  # %80+ eşleşme varsa bağlanma bölgesi say
                binding_sites.append({
                    'position': i,
                    'match_ratio': match_ratio
                })
                
        return binding_sites
        
    def is_suitable_for_pcr(self):
        """Primer'in PCR için uygunluğunu kontrol et"""
        # Primer kontrolü kriterleri
        tm_ok = 55 <= self.tm <= 65
        gc_ok = 0.4 <= self.gc_content <= 0.6
        length_ok = 18 <= len(self.sequence) <= 30
        hairpin_ok = self.hairpin_score < 0.2
        dimer_ok = self.self_dimer_score < 0.2
        
        return {
            'suitable': tm_ok and gc_ok and length_ok and hairpin_ok and dimer_ok,
            'tm': tm_ok,
            'gc': gc_ok,
            'length': length_ok,
            'hairpin': hairpin_ok,
            'dimer': dimer_ok
        }


class PrimerDesigner:
    """Primer tasarım algoritmaları"""
    
    def __init__(self, template):
        """
        template: Primer tasarlanacak DNA dizisi
        """
        self.template = template if isinstance(template, DNASequence) else DNASequence(template)
        
    def design_primers(self, target_region=None, product_size_range=(100, 1000), **kwargs):
        """
        Hedef bölge için primer çifti tasarla
        
        target_region: (başlangıç, bitiş) formatında hedef bölge. None ise tüm template kullanılır.
        product_size_range: (min, max) formatında istenen ürün boyutu
        """
        # Varsayılan parametreler
        tm_range = kwargs.get('tm_range', (55, 65))
        gc_range = kwargs.get('gc_range', (0.4, 0.6))
        primer_length_range = kwargs.get('primer_length_range', (18, 25))
        
        # Hedef bölge belirlenmemişse tüm diziyi kullan
        if target_region is None:
            target_region = (0, len(self.template.sequence))
            
        # Önerilen primer bölgelerini bul
        forward_region = self._find_primer_region(
            target_region[0],
            target_region[0] + 200,
            tm_range,
            gc_range,
            primer_length_range
        )
        
        reverse_region = self._find_primer_region(
            max(target_region[1] - 200, target_region[0] + product_size_range[0]),
            target_region[1],
            tm_range,
            gc_range,
            primer_length_range,
            reverse=True
        )
        
        if forward_region and reverse_region: