import matplotlib.pyplot as plt
import numpy as np

def plot_pcr_results(results, title="PCR Simülasyon Sonuçları"):
    """
    PCR simülasyon sonuçlarını görselleştir
    
    Parameters:
    -----------
    results : dict
        PCR simülasyon sonuçları
    title : str
        Grafik başlığı
    """
    plt.figure(figsize=(12, 8))
    
    # 1. Alt grafik: Kopya sayısı (logaritmik)
    plt.subplot(2, 2, 1)
    plt.semilogy(results["copy "])