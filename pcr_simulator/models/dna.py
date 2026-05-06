import numpy as np
import re

class DNASequence:
    """DNA dizisi modeli ve analizleri"""
    
    def __init__(self, sequence):
        """
        sequence: DNA dizisi (string)
        """
        self.sequence = sequence.upper()
        self._validate_sequence()
        self._analyze_sequence()
        
    def _validate_sequence(self):
        """DNA dizisini doğrula"""
        valid_chars = set("ATGCN")
        if not all(c in valid_chars for c in self.sequence):
            invalid_chars = set(self.sequence) - valid_chars
            raise ValueError(f"Geçersiz DNA karakterleri: {invalid_chars}")
    
    def _analyze_sequence(self):
        """DNA dizisinin özelliklerini analiz et"""
        self.length = len(self.sequence)
        self.gc_content = self._calculate_gc_content()
        self.tm = self._calculate_tm()
        
    def _calculate_gc_content(self):
        """GC içeriğini hesapla"""
        gc_count = self.sequence.count('G') + self.sequence.count('C')
        return gc_count / self.length if self.length > 0 else 0
        
    def _calculate_tm(self):
        """Erime sıcaklığını hesapla"""
        # Uzunluğa bağlı farklı Tm formülleri kullan
        if self.length < 14:
            # Wallace kuralı
            return 2 * (self.sequence.count('A') + self.sequence.count('T')) + 4 * (self.sequence.count('G') + self.sequence.count('C'))
        else:
            # Daha sofistike Tm hesaplama formülü (basitleştirilmiş)
            return 64.9 + 41 * (self.gc_content - 0.41) - 500 / self.length
            
    def find_restriction_sites(self, enzyme_pattern):
        """Kısıtlama enzimi kesim bölgelerini bul"""
        return [m.start() for m in re.finditer(enzyme_pattern, self.sequence)]
        
    def get_complement(self):
        """Tamamlayıcı diziyi döndür"""
        complement_map = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
        return ''.join(complement_map.get(base, 'N') for base in self.sequence)
        
    def get_reverse_complement(self):
        """Ters tamamlayıcı diziyi döndür"""
        return self.get_complement()[::-1]
        
    def calculate_hairpin_potential(self):
        """Hairpin oluşturma potansiyelini hesapla"""
        # Basit bir hairpin analizi
        # Gerçek hesaplama daha karmaşık olacaktır
        hairpin_score = 0
        min_loop_size = 3
        
        for i in range(len(self.sequence) - 4):
            for j in range(i + min_loop_size + 2, len(self.sequence)):
                # Potansiyel stem bölgelerini kontrol et
                if self._bases_are_complementary(self.sequence[i], self.sequence[j]):
                    hairpin_score += 1
                    
        return hairpin_score / len(self.sequence)  # Normalize edilmiş puan
        
    def _bases_are_complementary(self, base1, base2):
        """İki bazın tamamlayıcı olup olmadığını kontrol et"""
        complements = {
            'A': 'T', 'T': 'A',
            'G': 'C', 'C': 'G'
        }
        return complements.get(base1) == base2